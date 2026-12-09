"""Peeling a potato with a peeler: how much flesh goes, and the skin in one strip.

Depth.  The flesh between the skin and its inner parallel surface at depth h
has volume (Steiner)

    V(h) = A h − M h² + (K/3) h³,     M = ∫ H dA,   K = ∫ K dA = 4π,

because the parallel surface at depth t has area element (1 − tκ₁)(1 − tκ₂) dA.
It holds while the parallel surfaces stay embedded (h below the inner reach,
at most 1/κ_max).  For small h the loss is about A·h, so by the isoperimetric
inequality a ball of the same volume loses the least.

Strip.  Let d be the geodesic distance from the end where peeling starts
(|∇d| = 1) and ψ an angle that turns once around each end.  The centre line of
the peeler is the level set

    d / w − ψ / 2π ∈ ℤ,

an Archimedean spiral in (d, ψ): at the same angle consecutive turns are w
apart in d, so the strip is w wide and about A / w long.  Laid flat, a narrow
strip keeps the geodesic curvature κ_g of its centre line (the development of
a surface curve), so by Gauss–Bonnet a turn around the cap D already peeled
turns by 2π − ∫_D K dA: the flat peel coils, straightens where the cap holds
2π (half of 4π), then coils the other way.  A spiral from one end follows one
branch only: every further maximum of d (a finger, a big knob) needs its own
strip, and on a sphere #max = #saddle + 1 (Morse).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree

from .dec import MeshOperators, principal_curvatures
from .mesh import Mesh, edges_unique, normalize, vertex_normals

__all__ = [
    "total_curvatures", "shell_volume", "ball_shell_volume", "pole_angle", "spiral_centerlines", "resample",
    "geodesic_curvature", "develop", "strip", "turn_spacing", "turning_per_turn", "persistent_maxima",
    "Peel", "peel", "peel_scene", "flat_svg",
]

TWO_PI = 2.0 * np.pi


def _wrap(a):
    return (a + np.pi) % TWO_PI - np.pi


# ---------------------------------------------------------------------------
# depth: Steiner's formula
# ---------------------------------------------------------------------------

def total_curvatures(V: np.ndarray, F: np.ndarray) -> tuple[float, float, float]:
    """Area ``A``, total mean curvature ``M = ∫H dA`` and total Gaussian curvature ``∫K dA`` of a closed mesh.

    ``M`` is Steiner's edge sum ½ Σ ℓ_e θ_e, with θ_e the signed angle between
    the normals of the two faces at the edge (> 0 where the surface is convex);
    ``∫K dA`` is the sum of angle defects, exactly 2πχ.
    """
    V = np.asarray(V, dtype=float)
    F = np.asarray(F, dtype=np.int64)
    ops = MeshOperators(V, F)
    n, m = len(V), len(F)
    a, b = F.ravel(), np.roll(F, -1, axis=1).ravel()     # half-edge a → b of face ⌊k/3⌋
    face = np.repeat(np.arange(m), 3)
    key = a * n + b
    order = np.argsort(key)
    twin = order[np.searchsorted(key[order], b * n + a)]
    if not np.array_equal(key[twin], b * n + a):
        raise ValueError("the mesh is not closed")
    one = a < b
    n1, n2 = ops.face_normal[face[one]], ops.face_normal[face[twin[one]]]
    e = V[b[one]] - V[a[one]]
    ell = np.linalg.norm(e, axis=1)
    sin = np.einsum("ij,ij->i", np.cross(n1, n2), e) / np.maximum(ell, 1e-300)
    theta = np.arctan2(sin, np.einsum("ij,ij->i", n1, n2))
    return ops.total_area, 0.5 * float((ell * theta).sum()), float(ops.angle_defect().sum())


def shell_volume(area: float, mean_curvature: float, h, gauss_curvature: float = 4.0 * np.pi):
    """Steiner: the volume between a closed surface and its inner parallel surface at depth ``h``."""
    h = np.asarray(h, dtype=float)
    return area * h - mean_curvature * h ** 2 + gauss_curvature * h ** 3 / 3.0


def ball_shell_volume(volume: float, h):
    """The same shell on a ball of the given volume: 4π/3 (R³ − (R − h)³)."""
    R = (3.0 * volume / (4.0 * np.pi)) ** (1.0 / 3.0)
    h = np.minimum(np.asarray(h, dtype=float), R)
    return 4.0 * np.pi / 3.0 * (R ** 3 - (R - h) ** 3)


# ---------------------------------------------------------------------------
# strip: the spiral d/w − ψ/2π ∈ ℤ
# ---------------------------------------------------------------------------

def pole_angle(U: np.ndarray, north: np.ndarray, south: np.ndarray) -> np.ndarray:
    """An angle on the unit sphere that turns once around ``north`` and once around ``south``.

    Stereographic projection from ``north`` sends it to ∞ and ``south`` to z_s;
    ψ = arg(z − z_s).  For antipodal poles this is the longitude.
    """
    p = normalize(np.asarray(north, dtype=float))
    e1 = normalize(np.cross(p, [1.0, 0.0, 0.0] if abs(p[0]) < 0.9 else [0.0, 1.0, 0.0]))
    e2 = np.cross(p, e1)

    def stereo(X):
        X = np.atleast_2d(X)
        return (X @ e1 + 1j * (X @ e2)) / np.maximum(1.0 - X @ p, 1e-12)

    return np.angle(stereo(U) - stereo(south)[0])


def spiral_centerlines(V: np.ndarray, F: np.ndarray, d: np.ndarray, psi: np.ndarray, w: float,
                       poles=()) -> list[dict]:
    """Polylines of the level set ``d/w − ψ/2π ∈ ℤ`` (ψ read modulo 2π).

    Returns chains, longest first.  Each is a dict with ``points`` (k, 3),
    ``edges`` (k, 2) vertex pairs, ``t`` (k,) the position on the edge,
    ``turn`` (k,) = d/w (increasing along the chain) and ``closed``.  Faces
    around the poles, where ψ is undefined, are left out.
    """
    V = np.asarray(V, dtype=float)
    F = np.asarray(F, dtype=np.int64)
    d = np.asarray(d, dtype=float)
    psi = np.asarray(psi, dtype=float)
    n, m = len(V), len(F)

    # ψ unwrapped inside every face; faces around a pole wind once and are left out
    p = psi[F]
    q1 = p[:, 0] + _wrap(p[:, 1] - p[:, 0])
    q2 = q1 + _wrap(p[:, 2] - p[:, 1])
    winding = np.rint((q2 + _wrap(p[:, 0] - p[:, 2]) - p[:, 0]) / TWO_PI).astype(np.int64)
    ok = winding == 0
    if len(poles):
        ok &= ~np.isin(F, np.asarray(list(poles))).any(axis=1)
    Q = np.stack([p[:, 0], q1, q2], axis=1)
    shift = np.rint((Q - p) / TWO_PI).astype(np.int64)            # Q = ψ + 2π·shift

    # crossings on edges, in each edge's own frame (anchored at its lower vertex)
    E = edges_unique(F)
    a, b = E[:, 0], E[:, 1]
    ga = d[a] / w - psi[a] / TWO_PI
    gb = d[b] / w - (psi[a] + _wrap(psi[b] - psi[a])) / TWO_PI
    lo = np.floor(np.minimum(ga, gb)).astype(np.int64) + 1
    cnt = np.maximum(np.floor(np.maximum(ga, gb)).astype(np.int64) - lo + 1, 0)
    start = np.cumsum(cnt) - cnt
    ce = np.repeat(np.arange(len(E)), cnt)
    cn = np.repeat(lo, cnt) + np.arange(cnt.sum()) - np.repeat(start, cnt)
    ct = (cn - ga[ce]) / (gb[ce] - ga[ce])
    cp = V[a[ce]] + ct[:, None] * (V[b[ce]] - V[a[ce]])
    cturn = (d[a[ce]] + ct * (d[b[ce]] - d[a[ce]])) / w

    # pair the crossings of each face level by level (face frame = edge frame − shift of the lower vertex)
    fa, fb = F, np.roll(F, -1, axis=1)
    lo_v, hi_v = np.minimum(fa, fb), np.maximum(fa, fb)
    ekey = a * n + b
    fe = np.searchsorted(ekey, (lo_v * n + hi_v).ravel()).reshape(m, 3)
    corner = np.arange(3)[None, :]
    lo_corner = np.where(fa < fb, corner, (corner + 1) % 3)
    fflat, cflat = np.repeat(np.arange(m), 3), np.tile(np.arange(3), m)
    eflat = fe.ravel()
    keep = ok[fflat] & (cnt[eflat] > 0)
    fflat, cflat, eflat = fflat[keep], cflat[keep], eflat[keep]
    k = cnt[eflat]
    inc_f, inc_c = np.repeat(fflat, k), np.repeat(cflat, k)
    inc_x = np.repeat(start[eflat], k) + np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)
    inc_n = cn[inc_x] - shift[inc_f, lo_corner[inc_f, inc_c]]
    if len(inc_x) == 0:
        return []
    span = int(inc_n.max() - inc_n.min() + 1)
    gkey = inc_f * span + (inc_n - inc_n.min())
    order = np.argsort(gkey, kind="stable")
    gkey, inc_x = gkey[order], inc_x[order]
    uniq, first, count = np.unique(gkey, return_index=True, return_counts=True)
    pairs = first[count == 2]
    seg = np.stack([inc_x[pairs], inc_x[pairs + 1]], axis=1)

    # walk the chains
    nx = len(ce)
    nb = np.full((nx, 2), -1, dtype=np.int64)
    deg = np.zeros(nx, dtype=np.int64)
    for u, v in seg:
        if deg[u] < 2 and deg[v] < 2:
            nb[u, deg[u]] = v
            deg[u] += 1
            nb[v, deg[v]] = u
            deg[v] += 1
    seen = np.zeros(nx, dtype=bool)
    chains = []

    def walk(s):
        path, prev, cur = [s], -1, s
        seen[s] = True
        while True:
            nxt = nb[cur, 0] if nb[cur, 0] != prev else nb[cur, 1]
            if nxt < 0 or seen[nxt]:
                return path, nxt >= 0 and nxt == s
            path.append(nxt)
            seen[nxt] = True
            prev, cur = cur, nxt

    for s in np.flatnonzero(deg == 1):
        if not seen[s]:
            chains.append(walk(s))
    for s in np.flatnonzero(deg == 2):
        if not seen[s]:
            chains.append(walk(s))
    out = []
    for path, closed in chains:
        idx = np.asarray(path)
        if len(idx) < 2:
            continue
        if not closed and cturn[idx[-1]] < cturn[idx[0]]:
            idx = idx[::-1]
        P = cp[idx]
        out.append(dict(points=P, edges=np.stack([a[ce[idx]], b[ce[idx]]], axis=1), t=ct[idx], turn=cturn[idx],
                        closed=bool(closed), length=float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())))
    out.sort(key=lambda c: -c["length"])
    return out


def resample(P: np.ndarray, step: float):
    """Uniform arc-length samples of a polyline: ``(Q, i, f)`` with Q = (1 − f) P[i] + f P[i + 1]."""
    P = np.asarray(P, dtype=float)
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
    q = np.arange(0.0, s[-1], step)
    i = np.clip(np.searchsorted(s, q, side="right") - 1, 0, len(P) - 2)
    f = (q - s[i]) / np.maximum(s[i + 1] - s[i], 1e-300)
    return P[i] + f[:, None] * (P[i + 1] - P[i]), i, f


def geodesic_curvature(P: np.ndarray, N: np.ndarray, step: float) -> np.ndarray:
    """κ_g of a uniformly sampled surface curve: the curvature vector against n × T (> 0 turning left)."""
    k = np.zeros(len(P))
    if len(P) < 3:
        return k
    T = normalize(P[2:] - P[:-2])
    acc = (P[2:] - 2.0 * P[1:-1] + P[:-2]) / step ** 2
    k[1:-1] = np.einsum("ij,ij->i", acc, np.cross(N[1:-1], T))
    k[0], k[-1] = k[1], k[-2]
    return k


def develop(kappa: np.ndarray, step: float) -> np.ndarray:
    """The plane curve with curvature ``kappa`` (arc-length step ``step``): the strip laid flat."""
    th = np.concatenate([[0.0], np.cumsum(0.5 * (kappa[1:] + kappa[:-1]) * step)])
    xy = np.zeros((len(kappa), 2))
    mid = 0.5 * (th[1:] + th[:-1])
    xy[1:, 0] = np.cumsum(np.cos(mid) * step)
    xy[1:, 1] = np.cumsum(np.sin(mid) * step)
    return xy


def strip(chain: dict, normals: np.ndarray, w: float, smoothing: float | None = None):
    """Centre line of one chain at uniform steps, with its normals, turn, κ_g and the flat development.

    ``normals`` are vertex normals of the mesh the chain was cut on.  The
    level set zig-zags across triangles; a Gaussian of ``smoothing`` mm
    (default w/5) evens that out before κ_g is taken.  Returns
    ``(P, N, turn, kappa_g, flat, step)``.
    """
    E, t = chain["edges"], chain["t"]
    Ne = normals[E[:, 0]] + t[:, None] * (normals[E[:, 1]] - normals[E[:, 0]])
    step = min(0.5, 0.05 * w)
    P, i, f = resample(chain["points"], step)
    N = normalize(Ne[i] + f[:, None] * (Ne[i + 1] - Ne[i]))
    T = chain["turn"][i] + f * (chain["turn"][i + 1] - chain["turn"][i])
    sig = (w / 5.0 if smoothing is None else smoothing) / step
    if sig > 0:
        P = gaussian_filter1d(P, sig, axis=0, mode="nearest")
        N = normalize(gaussian_filter1d(N, sig, axis=0, mode="nearest"))
    kg = geodesic_curvature(P, N, step)
    return P, N, T, kg, develop(kg, step), step


def turn_spacing(P: np.ndarray, turn: np.ndarray, w: float) -> np.ndarray:
    """Distance (chord) from each point of the centre line to the next turn, in units of w."""
    tree = cKDTree(P)
    inner = np.flatnonzero((turn > turn[0] + 0.5) & (turn < turn[-1] - 1.5))
    if not len(inner):
        return np.zeros(0)
    dist, idx = tree.query(P[inner], k=min(len(P), 256), distance_upper_bound=3.0 * w)
    gap = np.full(len(inner), np.inf)
    for r in range(dist.shape[1]):
        j = idx[:, r]
        ok = j < len(P)
        dT = np.where(ok, turn[np.minimum(j, len(P) - 1)] - turn[inner], 0.0)
        hit = ok & (dT > 0.5) & (dT < 1.5)
        gap = np.where(hit, np.minimum(gap, dist[:, r]), gap)
    return gap[np.isfinite(gap)] / w


def turning_per_turn(kappa_g: np.ndarray, turn: np.ndarray, step: float):
    """Total turning of the flat strip over each whole turn: ``(k, turning)`` for k = ⌈T₀⌉, ⌈T₀⌉ + 1, …"""
    ks, out = [], []
    for k in range(int(np.ceil(turn[0])), int(np.floor(turn[-1]))):
        sel = (turn >= k) & (turn < k + 1)
        if sel.sum() >= 4:
            ks.append(k)
            out.append(float(kappa_g[sel].sum() * step))
    return np.array(ks, dtype=np.int64), np.array(out)


def persistent_maxima(f: np.ndarray, edges: np.ndarray, min_persistence: float = 0.0):
    """Maxima of ``f`` on a graph with their persistence (superlevel sets, dimension 0).

    Returns ``(vertices, persistence)``, the global maximum first (persistence ∞),
    keeping maxima whose persistence is at least ``min_persistence``.
    """
    f = np.asarray(f, dtype=float)
    n = len(f)
    e = np.asarray(edges, dtype=np.int64)
    A = sp.csr_matrix((np.ones(2 * len(e)), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n))
    indptr, indices = A.indptr, A.indices
    order = np.argsort(-f, kind="stable")
    rank = np.empty(n, dtype=np.int64)
    rank[order] = np.arange(n)
    parent = np.full(n, -1, dtype=np.int64)
    top: dict[int, int] = {}
    pers: dict[int, float] = {}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for v in order:
        rv = rank[v]
        roots = {root(u) for u in indices[indptr[v]:indptr[v + 1]] if rank[u] < rv}
        if not roots:
            parent[v] = v
            top[v] = v
            continue
        main = min(roots, key=lambda r: rank[top[r]])
        for r in roots:
            if r != main:
                pers[top[r]] = f[top[r]] - f[v]
                parent[r] = main
        parent[v] = main
    g = top[root(order[0])]
    pers[g] = np.inf
    items = sorted(((p, t) for t, p in pers.items() if p >= min_persistence), key=lambda x: -x[0])
    return np.array([t for _, t in items], dtype=np.int64), np.array([p for p, _ in items])


# ---------------------------------------------------------------------------
# the whole peel of a generated potato
# ---------------------------------------------------------------------------

@dataclass
class Peel:
    width: float                 # w, mm: width of the strip
    depth: float                 # h, mm: thickness of the peel
    area: float                  # A, mm²
    volume: float                # mm³
    mean_curvature: float        # M = ∫H dA, mm
    gauss_curvature: float       # ∫K dA (= 4π)
    removed: float               # mm³ taken off at depth h (Steiner)
    ball_removed: float          # the same depth on a ball of the same volume
    reach: float                 # 1/κ_max: Steiner holds below this depth
    length: float                # mm, length of the centre line
    turns: float                 # number of turns of the spiral
    spacing: tuple               # 5 %, 50 %, 95 % of the distance between turns, in units of w
    pieces: int                  # maxima of d with persistence ≥ w: strips needed
    eyes_left: int               # eyes deeper than h: the peeler leaves them
    start: int                   # vertex where peeling starts (level 6)
    end: int                     # the farthest point
    vertices: np.ndarray         # level-6 surface the strip is cut on
    faces: np.ndarray
    distance: np.ndarray         # d on those vertices
    angle: np.ndarray            # ψ on those vertices
    path: np.ndarray             # (k, 3) centre line, uniform steps
    normals: np.ndarray          # (k, 3)
    turn: np.ndarray             # (k,) d/w along the centre line
    kappa_g: np.ndarray          # (k,) geodesic curvature
    flat: np.ndarray             # (k, 2) the centre line laid flat
    step: float                  # arc-length step of path and flat
    turning: np.ndarray          # per whole turn: total turning of the flat strip
    cap_curvature: np.ndarray    # per whole turn: ∫K dA over the cap peeled before it

    @property
    def removed_fraction(self) -> float:
        return self.removed / self.volume

    @property
    def excess_over_ball(self) -> float:
        return self.removed / self.ball_removed - 1.0

    def to_dict(self) -> dict:
        keys = ["width", "depth", "area", "volume", "mean_curvature", "gauss_curvature", "removed", "ball_removed",
                "reach", "length", "turns", "pieces", "eyes_left"]
        out = {k: (float(getattr(self, k)) if not isinstance(getattr(self, k), int) else getattr(self, k)) for k in keys}
        out.update(removed_fraction=self.removed_fraction, excess_over_ball=self.excess_over_ball,
                   spacing=[float(x) for x in self.spacing], length_over_area=self.length * self.width / self.area)
        return out


def _level6(pot):
    ex = pot.tuber.extras
    H = ex["hierarchy"]
    lv5, lv6, lv = ex["levels"]
    n6 = H.counts[lv6]
    return H, lv6, n6, pot.tuber.vertices[:n6], H.faces[lv6]


def peel(pot, width: float = 15.0, depth: float = 1.0, smoothing: float | None = None) -> Peel:
    """Peel a generated potato from its rose end (the apical bud) in one spiral strip.

    ``width`` and ``depth`` are in millimetres.  Uses the level-6 surface and the
    heat-method distance from the apical bud that :func:`generate` already
    computed.  ``smoothing`` (mm, default w/5) evens out the zig-zag of the
    level set across triangles before κ_g is taken.
    """
    w, h = float(width), float(depth)
    if w <= 0 or h <= 0:
        raise ValueError("width and depth must be positive")
    H, lv6, n6, X, F = _level6(pot)
    U = H.vertices[:n6]
    d = np.asarray(pot.tuber.extras["apex_distance"], dtype=float)
    start = int(pot.eyes[0].vertex)
    end = int(np.argmax(d))
    psi = pole_angle(U, U[start], U[end])

    # depth
    A, M, K = total_curvatures(X, F)
    vol = MeshOperators(X, F).volume()
    removed = float(shell_volume(A, M, h, K))
    k1, _, _, _ = principal_curvatures(X, F)
    reach = 1.0 / max(float(np.percentile(k1, 99.9)), 1e-9)

    # strip
    chains = spiral_centerlines(X, F, d, psi, w, poles=(start, end))
    if not chains:
        raise RuntimeError("no centre line found")
    main = chains[0]
    P, N, T, kg, flat, step = strip(main, vertex_normals(X, F), w, smoothing)
    gap = turn_spacing(P, T, w)
    spacing = tuple(float(x) for x in np.percentile(gap, [5, 50, 95])) if len(gap) else (np.nan,) * 3

    # Gauss–Bonnet, turn by turn: the cap peeled before turn k ends about w(k + ½) from the start
    ks, turning = turning_per_turn(kg, T, step)
    Kv = MeshOperators(X, F).angle_defect()
    cap = np.array([Kv[d < w * (k + 0.5)].sum() for k in ks])

    maxima, _ = persistent_maxima(d, edges_unique(F), min_persistence=w)
    return Peel(
        width=w, depth=h, area=A, volume=vol, mean_curvature=M, gauss_curvature=K, removed=removed,
        ball_removed=float(ball_shell_volume(vol, h)), reach=reach, length=main["length"], turns=float(T[-1] - T[0]),
        spacing=spacing, pieces=int(len(maxima)), eyes_left=int(sum(e.depth > h for e in pot.eyes)),
        start=start, end=end, vertices=X, faces=F, distance=d, angle=psi, path=P, normals=N, turn=T,
        kappa_g=kg, flat=flat, step=step, turning=turning, cap_curvature=cap,
    )


# ---------------------------------------------------------------------------
# pictures
# ---------------------------------------------------------------------------

FLESH = (0.93, 0.85, 0.62)


def _srgb_to_linear(c):
    c = np.asarray(c, dtype=float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def peel_scene(pot, pl: Peel, progress: float = 0.55, gap: float | None = None) -> list[Mesh]:
    """The potato peeled up to ``progress`` (0..1 of the strip) and the strip lying flat beside it.

    The peeled part is sunk by the depth and shows the flesh; the strip carries
    the skin it was cut from.
    """
    tuber = pot.tuber
    X, F, col = tuber.vertices, tuber.faces, tuber.colors
    H, lv6, n6, _, _ = _level6(pot)
    w = pl.width
    d = H.prolong(pl.distance, lv6)
    psi = np.angle(H.prolong(np.cos(pl.angle), lv6) + 1j * H.prolong(np.sin(pl.angle), lv6))
    g = d / w - psi / TWO_PI
    when = np.maximum(np.rint(g) + np.mod(psi, TWO_PI) / TWO_PI, 0.0)    # turn at which the blade passes
    T0, T1 = pl.turn[0], pl.turn[-1]
    cut = T0 + progress * (T1 - T0)
    soft = np.clip((cut - when) / 0.08 + 0.5, 0.0, 1.0)                  # a short ramp at the edge of the cut
    N = vertex_normals(X, F)
    Xp = X - (pl.depth * soft)[:, None] * N
    flesh = _srgb_to_linear(FLESH)
    C = col * (1 - soft[:, None]) + flesh[None, :] * soft[:, None]
    meshes = [Mesh(Xp, F, np.clip(C, 0, 1), name="tuber", material="skin")]

    # the strip that has come off, laid flat on the table, skin up
    upto = np.flatnonzero(pl.turn <= cut)
    if len(upto) > 8:
        k = upto[-1] + 1
        xy = pl.flat[:k]
        tang = np.gradient(xy, axis=0)
        tang /= np.maximum(np.linalg.norm(tang, axis=1, keepdims=True), 1e-12)
        left = np.stack([-tang[:, 1], tang[:, 0]], axis=1)
        across = np.linspace(-0.5, 0.5, 7)
        # skin colours: points of the surface strip, sampled by nearest vertex
        P, Nn = pl.path[:k], pl.normals[:k]
        Ts = normalize(np.gradient(P, axis=0))
        side = np.cross(Nn, Ts)
        tree = cKDTree(X)
        S = P[:, None, :] + (w * across)[None, :, None] * side[:, None, :]
        _, j = tree.query(S.reshape(-1, 3))
        Cs = col[j]
        # lay it out with the newest end beside the cut, leading away from the potato
        Q = (xy[:, None, :] + (w * across)[None, :, None] * left[:, None, :]).reshape(-1, 2)
        C = Xp[np.argmin(np.linalg.norm(X - pl.path[k - 1], axis=1))]
        mid_xy = 0.5 * (X.min(axis=0) + X.max(axis=0))[:2]
        out_dir = C[:2] - mid_xy
        out_dir = out_dir / max(np.linalg.norm(out_dir), 1e-9)
        end_t = tang[-1]
        ang = np.arctan2(-out_dir[1], -out_dir[0]) - np.arctan2(end_t[1], end_t[0])   # end tangent → toward the potato
        R2 = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
        Q2 = (Q - xy[-1]) @ R2.T
        reach_xy = np.max(np.linalg.norm(X[:, :2] - mid_xy, axis=1))
        gap = 0.12 * reach_xy if gap is None else gap
        Q2 += mid_xy + out_dir * (reach_xy + gap)
        thick = max(0.6 * pl.depth, 0.4)
        top = np.column_stack([Q2, np.full(len(Q2), thick)])
        nrow, ncol = k, len(across)
        idx = np.arange(nrow * ncol).reshape(nrow, ncol)
        a, b, c, e = idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]
        tri = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3), np.stack([a, c, e], -1).reshape(-1, 3)])
        if np.mean(np.cross(top[tri[:, 1]] - top[tri[:, 0]], top[tri[:, 2]] - top[tri[:, 0]])[:, 2]) < 0:
            tri = tri[:, ::-1]
        # a thin slab: top (skin), bottom (flesh) and the two long sides
        bot = top.copy()
        bot[:, 2] = 0.02
        V2 = np.concatenate([top, bot])
        nv = len(top)
        sides = []
        for col_i in (0, ncol - 1):
            r = idx[:, col_i]
            q0, q1 = r[:-1], r[1:]
            quad = [np.stack([q0, q1, q1 + nv], -1), np.stack([q0, q1 + nv, q0 + nv], -1)]
            s_ = np.concatenate(quad)
            sides.append(s_ if col_i == ncol - 1 else s_[:, ::-1])
        F2 = np.concatenate([tri, tri[:, ::-1] + nv, *sides])
        C2 = np.concatenate([Cs, np.repeat(flesh[None, :], nv, axis=0)])
        meshes.append(Mesh(V2, F2, np.clip(C2, 0, 1), name="peel", material="skin"))
    return meshes


def flat_svg(pl: Peel, scale: float = 1.0, stroke: str = "#5b4630", fill: str = "#c9a27a") -> str:
    """The strip laid flat as an SVG outline (millimetres × ``scale``)."""
    xy = pl.flat
    tang = np.gradient(xy, axis=0)
    tang /= np.maximum(np.linalg.norm(tang, axis=1, keepdims=True), 1e-12)
    left = np.stack([-tang[:, 1], tang[:, 0]], axis=1)
    L = xy + 0.5 * pl.width * left
    R = xy - 0.5 * pl.width * left
    ring = np.concatenate([L, R[::-1]]) * scale
    ring[:, 1] *= -1                                       # SVG y points down
    lo, hi = ring.min(axis=0), ring.max(axis=0)
    pad = 0.05 * float(np.max(hi - lo))
    lo, hi = lo - pad, hi + pad
    pts = " ".join(f"{x - lo[0]:.2f},{y - lo[1]:.2f}" for x, y in ring)
    cx = (xy * scale) * [1, -1]
    mid = " ".join(f"{x - lo[0]:.2f},{y - lo[1]:.2f}" for x, y in cx[:: max(1, len(cx) // 1500)])
    W, Hh = hi - lo
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.1f} {Hh:.1f}" width="{W:.0f}" height="{Hh:.0f}">'
            f'<polygon points="{pts}" fill="{fill}" stroke="{stroke}" stroke-width="{0.6 * scale:.2f}" stroke-linejoin="round"/>'
            f'<polyline points="{mid}" fill="none" stroke="{stroke}" stroke-opacity="0.35" stroke-width="{0.4 * scale:.2f}"/>'
            "</svg>\n")
