"""Intrinsic Delaunay triangulations: well-behaved Laplacians on any mesh.

The metric of a triangle mesh
-----------------------------
Gluing Euclidean triangles along their edges gives a *piecewise-flat metric* on
the surface.  It is determined by the edge lengths alone, and its curvature
sits at the vertices as cone angles ``Θ_v`` (angle defects ``2π − Θ_v``).  The
cotangent Laplacian, the heat method and the Vector Heat Method only ever ask
for this metric, but they also depend on the triangulation, and that is where
obtuse triangles hurt.  An edge whose opposite angles satisfy ``α + β > π`` gets
a negative weight ``(cot α + cot β)/2``.  ``L`` then stops being an M-matrix:
heat kernels change sign, the discrete maximum principle fails, and solutions
oscillate along the mesh.  A slender tuber stretches the icosphere about
threefold, and one edge in five ends up like this.

Intrinsic Delaunay triangulation (Bobenko & Springborn 2007)
-------------------------------------------------------------
Keep the vertices and the metric but change the edges.  An *intrinsic* edge is
a geodesic segment of the piecewise-flat metric, not necessarily a straight
segment in R³.  Flipping a non-Delaunay edge inside its two triangles, laid
out in the plane, is always possible.  The flip algorithm terminates
(Indermitte, Liebling, Troyanov & Clémençon 2001) and ends Delaunay:
``α + β ≤ π`` for every edge.  The cotangent Laplacian of the result

* has non-negative weights.  ``M + tL`` and ``κ²M + L`` are then M-matrices,
  so their inverses (heat kernels, SPDE solution operators) are entrywise
  non-negative and the discrete maximum principle holds;
* is the Laplacian *of the metric*.  It does not depend on the input mesh and
  is unique up to ties between co-circular vertices (Bobenko & Springborn 2007).

Signposts (Sharp, Soliman & Crane 2019)
---------------------------------------
The vertices are shared, so scalar fields move between the two triangulations
for free.  Tangent vectors take more care.  Every half-edge stores the
direction in which it leaves its tail, as a rescaled angle in that vertex's
tangent space (the charts of :mod:`potato_launcher.connection`).  Flips keep the cone
angles, so the charts of the input mesh remain valid.  A flipped edge's
direction is its neighbour's direction plus one corner angle.  A tangent field
computed on the intrinsic triangulation is therefore, chart for chart, a field
on the input mesh.

Patches
-------
A sub-triangulation spanned by some faces of a closed mesh keeps its signposts.
Every boundary half-edge remembers the direction of its missing twin, so
transport across the boundary edges is still defined.  The heat method and
the Vector Heat Method then run on a geodesic disk with free (Neumann)
boundary.  That is how the eyes get their charts at full resolution without a
global solve on the finest mesh.
"""

from __future__ import annotations

import math

import numpy as np

from .connection import Connection, chart_angle
from .dec import HeatGeodesics, MeshOperators

__all__ = ["IntrinsicTriangulation", "IntrinsicOperators", "patch_log_map"]


def _area(a, b, c):
    """Triangle area from side lengths (Kahan's stable Heron formula, vectorised)."""
    s = np.sort(np.stack([a, b, c]), axis=0)
    c, b, a = s[0], s[1], s[2]                      # a ≥ b ≥ c
    q = (a + (b + c)) * (c - (a - b)) * (c + (a - b)) * (a + (b - c))
    return 0.25 * np.sqrt(np.maximum(q, 0.0))


class IntrinsicTriangulation:
    """A triangulation of a piecewise-flat surface, stored as face slots.

    Half-edge ``3f + k`` runs from ``faces[f, k]`` to ``faces[f, (k+1) % 3]``.
    Its ``length``, its ``twin`` (−1 on the boundary of a patch) and its
    ``signpost`` (direction at the tail) are all the geometry there is.  The
    same convention numbers the corner records of
    :class:`potato_launcher.connection.Connection`.
    """

    def __init__(self, V: np.ndarray, F: np.ndarray):
        V = np.asarray(V, dtype=float)
        F = np.asarray(F, dtype=np.int64)
        n = len(V)
        self.n = n
        tail = F.ravel().copy()
        head = F[:, [1, 2, 0]].ravel()
        key, rkey = tail * n + head, head * n + tail
        order = np.argsort(key)
        pos = np.minimum(np.searchsorted(key[order], rkey), len(key) - 1)
        twin = order[pos]
        if not np.array_equal(key[twin], rkey):
            raise ValueError("an intrinsic triangulation needs a closed, consistently oriented 2-manifold")
        self.tail, self.twin = tail, twin
        self.length = np.linalg.norm(V[head] - V[tail], axis=1)
        ang = self.corner_angles()
        self.Theta = np.bincount(tail, weights=ang.ravel(), minlength=n)
        self.signpost = self._signposts(ang.ravel())
        self.twin_signpost = np.full(len(tail), np.nan)   # used on patch boundaries only
        self.flips = 0

    @classmethod
    def patch(cls, parent: "IntrinsicTriangulation", faces: np.ndarray) -> tuple["IntrinsicTriangulation", np.ndarray]:
        """The sub-triangulation of a closed ``parent`` spanned by ``faces``.

        Returns the patch and the parent ids of its vertices.  Lengths,
        signposts and cone angles are inherited; a boundary half-edge keeps the
        signpost of its twin in the parent.
        """
        faces = np.unique(np.asarray(faces, dtype=np.int64))
        loc = np.full(len(parent.tail) // 3, -1, dtype=np.int64)
        loc[faces] = np.arange(len(faces))
        h = (3 * faces[:, None] + np.arange(3)).ravel()
        vid, tail = np.unique(parent.tail[h], return_inverse=True)
        tw = parent.twin[h]
        ftw = loc[tw // 3]
        self = cls.__new__(cls)
        self.n = len(vid)
        self.tail = tail.astype(np.int64)
        self.twin = np.where(ftw >= 0, 3 * ftw + tw % 3, -1)
        self.length = parent.length[h].copy()
        self.signpost = parent.signpost[h].copy()
        self.twin_signpost = np.where(self.twin < 0, parent.signpost[tw], np.nan)
        self.Theta = parent.Theta[vid].copy()
        self.flips = 0
        return self, vid

    # -- geometry from lengths ---------------------------------------------------
    @property
    def faces(self) -> np.ndarray:
        return self.tail.reshape(-1, 3)

    def face_areas(self) -> np.ndarray:
        l = self.length.reshape(-1, 3)
        return _area(l[:, 0], l[:, 1], l[:, 2])

    def corner_cotangents(self) -> np.ndarray:
        """``cot`` of the angle at corner k, opposite the side ``l[:, (k+1) % 3]``."""
        l = self.length.reshape(-1, 3)
        four_area = 4.0 * np.maximum(self.face_areas(), 1e-300)
        return np.stack([(l[:, k] ** 2 + l[:, (k + 2) % 3] ** 2 - l[:, (k + 1) % 3] ** 2) / four_area
                         for k in range(3)], axis=1)

    def corner_angles(self) -> np.ndarray:
        return np.arctan2(1.0, self.corner_cotangents())

    def edge_cotan_weights(self) -> np.ndarray:
        """``cot α + cot β`` per half-edge (equal on twins); negative ⇔ not Delaunay; ``inf`` on the boundary."""
        cot = self.corner_cotangents().ravel()
        h = np.arange(len(self.tail))
        opp = cot[3 * (h // 3) + (h % 3 + 2) % 3]
        tw = self.twin
        return np.where(tw >= 0, opp + opp[np.maximum(tw, 0)], np.inf)

    def transport_angles(self) -> np.ndarray:
        """Levi-Civita transport ``ρ_ij = θ_ji + π − θ_ij`` across every half-edge (Connection's convention)."""
        tw = self.twin
        other = np.where(tw >= 0, self.signpost[np.maximum(tw, 0)], self.twin_signpost)
        return other + np.pi - self.signpost

    def chart_angle(self, V: np.ndarray, vertex: int, vec: np.ndarray, normal: np.ndarray) -> float:
        """Angle of an ambient tangent vector in the chart at ``vertex`` (input mesh only: no flips yet)."""
        if self.flips:
            raise ValueError("ambient directions are defined on the input mesh, before any flip")
        out = np.nonzero(self.tail == vertex)[0]
        order = np.argsort(self.signpost[out])
        out = out[order]
        heads = self.tail[3 * (out // 3) + (out % 3 + 1) % 3]
        return chart_angle(V, vertex, heads, self.signpost[out], vec, normal)

    def _signposts(self, ang: np.ndarray) -> np.ndarray:
        n, tail, twin = self.n, self.tail, self.twin
        h = np.arange(len(tail))
        prev = 3 * (h // 3) + (h % 3 + 2) % 3
        first = np.full(n, -1, dtype=np.int64)
        first[tail[::-1]] = h[::-1]
        valence = np.bincount(tail, minlength=n)
        sig = np.zeros(len(tail))
        cur, cum = first.copy(), np.zeros(n)
        for step in range(int(valence.max())):
            act = np.nonzero(step < valence)[0]
            r = cur[act]
            sig[r] = cum[act]
            cum[act] += ang[r]
            cur[act] = twin[prev[r]]                 # next outgoing half-edge, counter-clockwise
        return sig * (2 * np.pi / self.Theta)[tail]

    # -- the flip algorithm ----------------------------------------------------------
    def flip_to_delaunay(self, tol: float = 1e-12, max_flips: int | None = None) -> int:
        """Flip non-Delaunay edges until ``cot α + cot β ≥ 0`` on every interior edge; returns the number of flips."""
        tail = self.tail.tolist()
        twin = self.twin.tolist()
        ln = self.length.tolist()
        sig = self.signpost.tolist()
        tsig = self.twin_signpost.tolist()
        scale = (2 * np.pi / self.Theta).tolist()
        w = self.edge_cotan_weights()
        # A stack of slots to examine.  Flips move edges between the slots of the two faces, so
        # instead of tracking membership every flip pushes all four boundary slots of its quad;
        # a stale or repeated entry only costs one Delaunay test.
        stack = np.nonzero((w < -tol) & (np.arange(len(w)) < self.twin))[0].tolist()
        limit = max_flips if max_flips is not None else 50 * len(tail)
        sqrt, atan2, hypot, tau = math.sqrt, math.atan2, math.hypot, 2 * math.pi
        flips = 0
        while stack:
            h = stack.pop()
            t = twin[h]
            if t < 0:                                   # boundary edges are never flipped
                continue
            fa, ka = divmod(h, 3)
            fb, kb = divmod(t, 3)
            if fa == fb:
                continue
            hn, hp = 3 * fa + (ka + 1) % 3, 3 * fa + (ka + 2) % 3
            tn, tp = 3 * fb + (kb + 1) % 3, 3 * fb + (kb + 2) % 3
            c, d = tail[hp], tail[tp]
            if c == d:
                continue
            lab, lbc, lca, lad, ldb = ln[h], ln[hn], ln[hp], ln[tn], ln[tp]
            # lay the quad out in the plane: a = (0, 0), b = (lab, 0), c above, d below
            cx = (lab * lab + lca * lca - lbc * lbc) / (2.0 * lab)
            cy = sqrt(max(lca * lca - cx * cx, 0.0))
            dx = (lab * lab + lad * lad - ldb * ldb) / (2.0 * lab)
            dy = -sqrt(max(lad * lad - dx * dx, 0.0))
            if cy <= 0.0 or dy >= 0.0:
                continue
            # cot of the angles at c and at d, opposite the edge ab
            cot_c = ((-cx) * (lab - cx) + cy * cy) / (lab * cy)
            cot_d = ((-dx) * (lab - dx) + dy * dy) / (lab * -dy)
            if cot_c + cot_d >= -tol:
                continue
            lcd = hypot(cx - dx, cy - dy)
            # corner angles of the new triangles at c (in d,c,a) and at d (in c,d,b)
            ux, uy, vx, vy = -cx, -cy, dx - cx, dy - cy
            ang_c = atan2(abs(ux * vy - uy * vx), ux * vx + uy * vy)
            ux, uy, vx, vy = lab - dx, -dy, cx - dx, cy - dy
            ang_d = atan2(abs(ux * vy - uy * vx), ux * vx + uy * vy)
            s_cd = (sig[hp] + scale[c] * ang_c) % tau     # c→a, then counter-clockwise to c→d
            s_dc = (sig[tp] + scale[d] * ang_d) % tau     # d→b, then counter-clockwise to d→c
            x_hp, x_tn, x_tp, x_hn = twin[hp], twin[tn], twin[tp], twin[hn]
            m_hp = (tail[hp], ln[hp], sig[hp], tsig[hp])
            m_tn = (tail[tn], ln[tn], sig[tn], tsig[tn])
            m_tp = (tail[tp], ln[tp], sig[tp], tsig[tp])
            m_hn = (tail[hn], ln[hn], sig[hn], tsig[hn])
            # face A becomes (d, c, a), face B becomes (c, d, b)
            tail[h], ln[h], sig[h] = d, lcd, s_dc
            tail[hn], ln[hn], sig[hn], tsig[hn] = m_hp
            tail[hp], ln[hp], sig[hp], tsig[hp] = m_tn
            tail[t], ln[t], sig[t] = c, lcd, s_cd
            tail[tn], ln[tn], sig[tn], tsig[tn] = m_tp
            tail[tp], ln[tp], sig[tp], tsig[tp] = m_hn
            for slot, x in ((hn, x_hp), (hp, x_tn), (tn, x_tp), (tp, x_hn)):
                twin[slot] = x
                if x >= 0:
                    twin[x] = slot
            flips += 1
            if flips > limit:
                raise RuntimeError("edge flipping did not terminate")
            stack.extend((hn, hp, tn, tp))
        self.tail = np.asarray(tail, dtype=np.int64)
        self.twin = np.asarray(twin, dtype=np.int64)
        self.length = np.asarray(ln)
        self.signpost = np.asarray(sig)
        self.twin_signpost = np.asarray(tsig)
        self.flips += flips
        self.non_delaunay = int((self.edge_cotan_weights() < -tol).sum() // 2)
        return flips


class IntrinsicOperators(MeshOperators):
    """Operators of the intrinsic Delaunay triangulation of a mesh.

    The vertices, the piecewise-flat metric and the tangent charts are those of
    the input mesh; only the edges differ.  Every intrinsic triangle is laid out
    in its own plane, so face gradients live in per-face frames.  That is all
    the heat method, the Vector Heat Method and the SPDE samplers need.
    Extrinsic quantities (normals, mean curvature, volume) belong to the input
    mesh and are refused here.
    """

    def __init__(self, V: np.ndarray, F: np.ndarray, delaunay: bool = True):
        self.input = MeshOperators(V, F)
        self.tri = IntrinsicTriangulation(V, F)
        self.flips = self.tri.flip_to_delaunay() if delaunay else 0
        self.V = self.input.V
        self.n = self.input.n
        self._layout()

    @classmethod
    def from_triangulation(cls, tri: IntrinsicTriangulation) -> "IntrinsicOperators":
        """Operators of a given (for instance patch) triangulation; there is no input mesh."""
        self = cls.__new__(cls)
        self.input, self.tri, self.flips, self.V, self.n = None, tri, tri.flips, None, tri.n
        self._layout()
        return self

    def _layout(self) -> None:
        self.F = self.tri.faces
        l = self.tri.length.reshape(-1, 3)
        x = (l[:, 0] ** 2 + l[:, 2] ** 2 - l[:, 1] ** 2) / (2.0 * l[:, 0])
        y = np.sqrt(np.maximum(l[:, 2] ** 2 - x ** 2, 0.0))
        zero = np.zeros(len(l))
        p0 = np.zeros((len(l), 3))
        p1 = np.stack([l[:, 0], zero, zero], axis=1)
        p2 = np.stack([x, y, zero], axis=1)
        self._set_faces(np.stack([p2 - p1, p0 - p2, p1 - p0], axis=1))

    def _extrinsic(self, *_a, **_k):
        raise NotImplementedError("extrinsic quantity: use the input mesh (IntrinsicOperators.input)")

    vertex_normal = property(_extrinsic)
    vertex_gradient = _extrinsic
    mean_curvature = _extrinsic
    volume = _extrinsic
    willmore_energy = _extrinsic


def patch_log_map(parent: IntrinsicTriangulation, faces: np.ndarray, source: int, ref_angle: float | None,
                  t_factor: float = 1.0) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    """Geodesic polar coordinates at ``source`` on the patch of ``parent`` spanned by ``faces``.

    The patch (a geodesic disk around the source) is flipped to intrinsic
    Delaunay.  The heat method and the Vector Heat Method then run on it with
    free boundary.  Values are accurate well inside the disk; keep the disk
    about 1.5 times larger than the region you use.  Returns the parent
    vertex ids, the log map ``r e^{iθ}`` (θ from ``ref_angle``; ``None``
    when no reference is given) and the geodesic distance.
    """
    tri, vid = IntrinsicTriangulation.patch(parent, faces)
    tri.flip_to_delaunay()
    ops = IntrinsicOperators.from_triangulation(tri)
    s = int(np.searchsorted(vid, source))
    if s >= len(vid) or vid[s] != source:
        raise ValueError("the source vertex is not in the patch")
    d = HeatGeodesics(ops, t_factor).distance([s])
    lg = None if ref_angle is None else Connection(ops, t_factor).log_map(s, ref_angle, d)
    return vid, lg, d
