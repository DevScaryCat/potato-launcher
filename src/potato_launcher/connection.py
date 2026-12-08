"""Tangent vector fields: a discrete Levi-Civita connection and what it buys us.

Intrinsic tangent spaces
------------------------
At every vertex ``i`` the corner angles around ``i`` sum to ``Θ_i`` (= 2π minus
the angle defect).  Rescaling them by ``2π/Θ_i`` turns the one-ring into a
Euclidean angle chart: every outgoing half-edge ``i→j`` gets a direction
``θ_ij ∈ [0, 2π)`` and a tangent vector at ``i`` is a complex number
``z = r e^{iφ}`` (Knöppel, Crane, Pinkall & Schröder 2013; Sharp, Soliman &
Crane 2019).

Discrete Levi-Civita connection
-------------------------------
Parallel transport along the edge ``i→j`` maps the edge direction at ``i`` to
the edge direction at ``j``::

    ρ_ij = θ_ji + π − θ_ij,        z ↦ e^{iρ_ij} z,      ρ_ji = −ρ_ij (mod 2π)

**Discrete Gauss–Bonnet for the connection.**  The holonomy of a triangle
``K_f = Σ_{∂f} ρ`` equals ``Σ_{v∈f} α_v (2π − Θ_v)/Θ_v`` – each vertex's angle
defect is shared among its corners in proportion to the corner angles – hence
``Σ_f K_f = Σ_v (2π − Θ_v) = 2πχ`` exactly.

**Discrete Poincaré–Hopf.**  For a vertex-based field with angles ``φ_i`` the
index of a face is ``ind_f = (Σ_{ij∈∂f} wrap(φ_j − φ_i − ρ_ij) + K_f)/2π ∈ ℤ``.
Edge terms cancel in pairs, so ``Σ_f ind_f = χ`` – an exact, integer
statement.  For n-direction fields (line fields: n = 2) replace φ, ρ, K_f by
nφ, nρ, nK_f and divide by n: indices in ℤ/n, still summing to χ.

Vector Heat Method (Sharp, Soliman & Crane 2019)
------------------------------------------------
Short-time heat flow of vectors with the connection Laplacian
``(L^∇ z)_i = Σ_j w_ij (z_i − e^{iρ_ji} z_j)`` followed by normalisation
approximates parallel transport along shortest geodesics.  Transporting a
reference direction *and* the radial direction from a source gives the
logarithmic map ``log_p : M → T_pM`` – geodesic polar coordinates – which we
use as the chart for every eye.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .dec import MeshOperators, principal_curvatures

__all__ = ["Connection", "wrap_angle", "chart_angle", "banchoff_indices", "curvature_line_field"]


def wrap_angle(a):
    return (np.asarray(a) + np.pi) % (2 * np.pi) - np.pi


def chart_angle(V: np.ndarray, vertex: int, heads: np.ndarray, th: np.ndarray,
                vec: np.ndarray, normal: np.ndarray) -> float:
    """Intrinsic angle of an ambient tangent vector at ``vertex``.

    ``heads`` are the neighbours in counter-clockwise order and ``th`` their
    half-edge angles (``th[0] = 0``, increasing).  The map from extrinsic angles
    (in the plane ⟂ ``normal``) to intrinsic ones is piecewise linear over the
    one-ring.
    """
    b1 = vec - np.dot(vec, normal) * normal
    b1 /= np.linalg.norm(b1)
    b2 = np.cross(normal, b1)
    d = V[heads] - V[vertex]
    psi = np.arctan2(d @ b2, d @ b1)                           # extrinsic angles; ``vec`` sits at 0
    rel = np.mod(psi - psi[0], 2 * np.pi)                       # extrinsic angles from half-edge 0 (CCW)
    target = np.mod(-psi[0], 2 * np.pi)
    rel_ext = np.append(rel, 2 * np.pi)
    th_ext = np.append(th, 2 * np.pi)
    s = int(np.clip(np.searchsorted(rel_ext, target, side="right") - 1, 0, len(heads) - 1))
    w = (target - rel_ext[s]) / max(rel_ext[s + 1] - rel_ext[s], 1e-12)
    return float(th_ext[s] + w * (th_ext[s + 1] - th_ext[s]))


class Connection:
    def __init__(self, ops: MeshOperators, t_factor: float = 1.0, factorize: bool = True):
        """``ops`` may be a mesh's :class:`MeshOperators` or an :class:`~potato_launcher.intrinsic.IntrinsicOperators`.

        On an intrinsic triangulation the half-edge directions are its
        signposts, expressed in the charts of the input mesh.  Fields computed
        here therefore live on the input mesh, and the conversions to and from
        ambient vectors are delegated to the input mesh's connection.
        """
        self.ops = ops
        F = ops.F
        n = ops.n
        self.n = n
        # corner records r: vertex v, outgoing half-edges v→j (first) and v→l (next, CCW)
        v = F.ravel()
        j = F[:, [1, 2, 0]].ravel()
        l = F[:, [2, 0, 1]].ravel()
        self.rec_v, self.rec_j, self.rec_l = v, j, l
        tri = getattr(ops, "tri", None)
        if tri is None:
            self._ext_conn = self
            a = np.arctan2(1.0, ops.cot).ravel()               # corner angles in (0, π)
            r = np.arange(len(v))
            prev = 3 * (r // 3) + (r % 3 + 2) % 3              # record of the half-edge l→v
            key = v * n + j
            order = np.argsort(key)
            self._keys, self._order = key[order], order
            self.opp = self._rec(j, v)
            nxt = self.opp[prev]                               # v→l, the next half-edge counter-clockwise
            self.Theta = np.bincount(v, weights=a, minlength=n)
            self.valence = np.bincount(v, minlength=n)
            maxval = int(self.valence.max())
            first = np.full(n, -1, dtype=np.int64)
            first[v[::-1]] = r[::-1]
            theta = np.zeros(len(v))
            ring = np.full((n, maxval), -1, dtype=np.int64)
            cur = first.copy()
            cum = np.zeros(n)
            for step in range(maxval):
                act = np.nonzero(step < self.valence)[0]
                rec = cur[act]
                theta[rec] = cum[act]
                ring[act, step] = j[rec]
                cum[act] += a[rec]
                cur[act] = nxt[rec]
            self.theta = theta * (2 * np.pi / self.Theta)[v]   # angle of half-edge v→j in T_v
            self.ring = ring                                   # neighbours in CCW order
            # transport across each half-edge record (v→j)
            self.rho = self.theta[self.opp] + np.pi - self.theta   # ρ_{v→j}
        else:
            # intrinsic triangulation: explicit twins (parallel edges may occur, −1 on a patch
            # boundary) and signposts in the charts of the input mesh
            self._ext_conn = None
            self.opp = tri.twin
            self.theta = tri.signpost
            self.rho = tri.transport_angles()
            self.Theta = tri.Theta
            self.ring = self.valence = None
        # connection Laplacian (Hermitian, positive semi-definite)
        c = 0.5 * ops.cot.ravel()[np.arange(len(v)).reshape(-1, 3)[:, [2, 0, 1]].ravel()]
        rows = np.concatenate([v, j, v, j])
        cols = np.concatenate([v, j, j, v])
        vals = np.concatenate([c, c, -c * np.exp(-1j * self.rho), -c * np.exp(1j * self.rho)]).astype(complex)
        self.Lc = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
        h = ops.mean_edge_length
        self.t = t_factor * h * h
        self._vheat = spla.splu((ops.M + self.t * self.Lc).tocsc().astype(complex)) if factorize else None

    # -- half-edge lookup ------------------------------------------------------
    def _rec(self, vv, jj):
        pos = np.searchsorted(self._keys, np.asarray(vv) * self.n + np.asarray(jj))
        return self._order[pos]

    def halfedge_angle(self, vv, jj):
        return self.theta[self._rec(vv, jj)]

    # -- conversions -------------------------------------------------------------
    @property
    def _ext(self) -> "Connection":
        """The input mesh's connection: same charts, used for conversions to and from ambient vectors."""
        if self._ext_conn is None:
            inp = getattr(self.ops, "input", None)
            if inp is None:
                raise ValueError("ambient conversions need the input mesh; a patch has none")
            self._ext_conn = Connection(inp, factorize=False)
        return self._ext_conn

    def extrinsic_to_angle(self, vertex: int, vec: np.ndarray, normal: np.ndarray) -> float:
        """Intrinsic angle of an ambient tangent vector at ``vertex`` (piecewise linear in the one-ring)."""
        if self._ext is not self:
            return self._ext.extrinsic_to_angle(vertex, vec, normal)
        nb = self.ring[vertex, : self.valence[vertex]]
        th = self.halfedge_angle(np.full(len(nb), vertex), nb)  # intrinsic angles, th[0] = 0, increasing
        return chart_angle(self.ops.V, vertex, nb, th, vec, normal)

    def field_from_ambient(self, X: np.ndarray, normals: np.ndarray) -> np.ndarray:
        """Represent an ambient tangent field (per vertex) as complex numbers in the intrinsic charts.

        Uses the reference half-edge of each vertex projected to its tangent
        plane; adequate for index computations (which only need the field
        angle up to a small, continuous error).
        """
        e, f = self._ext.tangent_basis(normals)
        return np.einsum("ij,ij->i", X, e) + 1j * np.einsum("ij,ij->i", X, f)

    def tangent_basis(self, normals: np.ndarray):
        """Ambient orthonormal frames (e, f) with e along the projected reference half-edge."""
        V = self.ops.V
        e = V[self.ring[:, 0]] - V
        e -= np.einsum("ij,ij->i", e, normals)[:, None] * normals
        e /= np.linalg.norm(e, axis=1, keepdims=True)
        return e, np.cross(normals, e)

    def connection_laplacian(self, n: int = 1) -> sp.csr_matrix:
        """Connection Laplacian for n-direction fields (z = e^{inφ}): transport e^{inρ}."""
        if n == 1:
            return self.Lc
        v, j = self.rec_v, self.rec_j
        c = 0.5 * self.ops.cot.ravel()[np.arange(len(v)).reshape(-1, 3)[:, [2, 0, 1]].ravel()]
        rows = np.concatenate([v, j, v, j])
        cols = np.concatenate([v, j, j, v])
        vals = np.concatenate([c, c, -c * np.exp(-1j * n * self.rho), -c * np.exp(1j * n * self.rho)])
        return sp.csr_matrix((vals.astype(complex), (rows, cols)), shape=(self.n, self.n))

    # -- Vector Heat Method --------------------------------------------------------
    def transport(self, source: int, angle: float) -> np.ndarray:
        """Unit vector field obtained by parallel transport of e^{i·angle} from ``source``."""
        y0 = np.zeros(self.n, dtype=complex)
        y0[source] = np.exp(1j * angle)
        y = self._vheat.solve(y0)
        return y / np.maximum(np.abs(y), 1e-300)

    def log_map(self, source: int, ref_angle: float, distance: np.ndarray) -> np.ndarray:
        """Discrete logarithmic map at ``source`` (complex: r e^{iθ}, θ from the reference direction)."""
        H = self.transport(source, ref_angle)
        r0 = np.zeros(self.n, dtype=complex)
        # outward radial direction at each neighbour j: opposite of the half-edge j→source
        back = self.opp[np.nonzero(self.rec_v == source)[0]]
        back = back[back >= 0]
        np.add.at(r0, self.rec_v[back], np.exp(1j * (self.theta[back] + np.pi)))
        R = self._vheat.solve(r0)
        theta = np.angle(R * np.conj(H))
        out = distance * np.exp(1j * theta)
        out[source] = 0.0
        return out

    # -- index theory ----------------------------------------------------------------
    def face_holonomy(self) -> np.ndarray:
        r = self.rho.reshape(-1, 3)
        return wrap_angle(r.sum(1))

    def face_indices(self, z: np.ndarray, n: int = 1) -> np.ndarray:
        """Poincaré–Hopf indices of a vertex-based n-direction field.

        ``z`` is the power representation (z = e^{inφ}; n = 1 vector fields,
        n = 2 line fields).  Returns integers for n = 1, multiples of 1/n
        otherwise; the sum is χ exactly.
        """
        phi = np.angle(z)
        v, j = self.rec_v.reshape(-1, 3), self.rec_j.reshape(-1, 3)
        rho = self.rho.reshape(-1, 3)
        d = wrap_angle(phi[j] - phi[v] - n * rho).sum(1)
        k = np.rint((d + n * self.face_holonomy()) / (2 * np.pi)).astype(int)
        return k if n == 1 else k / n


def banchoff_indices(conn: Connection, f: np.ndarray) -> np.ndarray:
    """Banchoff's critical-point indices of a function on the vertices.

    ``ind(v) = 1 − sc(v)/2`` with ``sc`` the number of sign changes of
    ``f − f(v)`` around the link (ties broken by vertex id).  Maxima and minima
    have index +1, saddles −1, monkey saddles −2; the sum is χ(M).
    """
    n = conn.n
    ring, val = conn.ring, conn.valence
    out = np.ones(n, dtype=int)
    idx = np.arange(n)
    nbv = np.where(ring >= 0, ring, 0)
    fv = f[nbv]
    up = (fv > f[:, None]) | ((fv == f[:, None]) & (nbv > idx[:, None]))
    sc = np.zeros(n, dtype=int)
    for k in range(ring.shape[1]):
        nxt = np.where(k + 1 < val, k + 1, 0)
        valid = k < val
        sc += (valid & (up[:, k] != up[idx, nxt])).astype(int)
    return out - sc // 2


def curvature_line_field(conn: Connection, smoothing: float = 0.0):
    """The principal line field and its umbilics.

    The principal directions form a line field (n = 2), written in power form
    ``q = (κ₁ − κ₂) e^{2iθ₁}`` (Rusinkiewicz 2004 for κ and θ).  If
    ``smoothing = ℓ > 0``, one implicit heat step ``(M + ℓ² L^∇₂) z = M q`` of the
    n = 2 connection Laplacian removes the noise of the discrete second fundamental
    form (Knöppel et al. 2013).  The singularities of ``z`` are the umbilics;
    their indices lie in ½ℤ and sum to χ (Poincaré–Hopf for line fields).

    Returns ``(z, face_indices, (κ₁, κ₂))``.
    """
    ops = conn.ops
    N = ops.vertex_normal
    k1, k2, d1, _ = principal_curvatures(ops.V, ops.F, N)
    c = conn.field_from_ambient(d1, N)
    z = (k1 - k2) * (c / np.maximum(np.abs(c), 1e-300)) ** 2
    if smoothing > 0:
        A = (ops.M + smoothing**2 * conn.connection_laplacian(2)).tocsc().astype(complex)
        z = spla.splu(A).solve(ops.M @ z)
    return z, conn.face_indices(z, n=2), (k1, k2)
