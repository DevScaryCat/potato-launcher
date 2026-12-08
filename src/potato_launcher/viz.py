"""Mathematical views: the structures behind a potato, drawn on the potato.

Every view takes a :class:`~potato_launcher.potato.Potato` and returns
``(meshes, overlays, info)`` for :func:`potato_launcher.render.render`; ``info``
holds the numbers a caption needs.

=================  ==========================================================
``conformal``      checkerboard in isothermal (Mercator) coordinates of the
                   uniformising map, coloured by the conformal factor
``geodesic``       heat-method distance from the apical bud, steepest-descent
                   geodesics from every eye to the apical bud
``logmap``         geodesic polar charts (Vector Heat Method log maps) at
                   every eye, with the parallel-transported reference ray
``morse``          lump field with isolines and its PL critical points
                   (Banchoff): #max + #min − #saddles = χ = 2
``umbilics``       lines of curvature of the smooth body and its umbilics,
                   index ±½ of the principal line field, Σ = χ = 2
``gauss``          Gaussian curvature; ∫K dA = 2πχ
``phyllotaxis``    the generative spiral through the eyes (golden angle)
``fracture``       areal growth strain driving the russet fracture network
=================  ==========================================================
"""

from __future__ import annotations

import numpy as np
import scipy.sparse.linalg as spla
from scipy.spatial import cKDTree

from .connection import Connection, banchoff_indices, curvature_line_field
from .curves import tube_mesh
from .dec import HeatGeodesics, MeshOperators, tangent_frame
from .intrinsic import IntrinsicOperators
from .mesh import Mesh, icosphere_hierarchy, normalize
from .render import Overlay
from .skin import sample_elimination, smoothstep, srgb_to_linear

__all__ = ["VIEWS", "colormap", "sphere_mesh", "curve_mesh", "trace_line_field", "sphere_to_surface"]

# sRGB anchor points of perceptually ordered maps (viridis/magma after van der Walt & Smith,
# cool–warm after Moreland 2009, a twilight-like cyclic map); interpolated in linear RGB
_ANCHORS = {
    "viridis": [(0.267, 0.005, 0.329), (0.283, 0.141, 0.458), (0.254, 0.265, 0.530), (0.207, 0.372, 0.553),
                (0.164, 0.471, 0.558), (0.128, 0.567, 0.551), (0.135, 0.659, 0.518), (0.267, 0.749, 0.441),
                (0.478, 0.821, 0.318), (0.741, 0.873, 0.150), (0.993, 0.906, 0.144)],
    "magma": [(0.001, 0.000, 0.014), (0.078, 0.054, 0.212), (0.232, 0.059, 0.437), (0.390, 0.100, 0.502),
              (0.550, 0.161, 0.506), (0.716, 0.215, 0.475), (0.868, 0.288, 0.409), (0.967, 0.439, 0.360),
              (0.994, 0.624, 0.427), (0.997, 0.812, 0.565), (0.987, 0.991, 0.750)],
    "coolwarm": [(0.230, 0.299, 0.754), (0.406, 0.537, 0.934), (0.602, 0.731, 0.999), (0.788, 0.845, 0.939),
                 (0.867, 0.867, 0.867), (0.930, 0.820, 0.761), (0.967, 0.657, 0.537), (0.887, 0.413, 0.324),
                 (0.706, 0.016, 0.150)],
    "twilight": [(0.886, 0.851, 0.888), (0.627, 0.678, 0.808), (0.369, 0.471, 0.737), (0.271, 0.271, 0.588),
                 (0.329, 0.180, 0.392), (0.522, 0.231, 0.384), (0.706, 0.396, 0.396), (0.827, 0.643, 0.553),
                 (0.886, 0.851, 0.888)],
}

INK = srgb_to_linear(np.array([0.06, 0.06, 0.07]))
CLAY = srgb_to_linear(np.array([0.86, 0.84, 0.80]))


def colormap(name: str, x) -> np.ndarray:
    """Linear-RGB colours of a perceptual map at x ∈ [0, 1]."""
    a = srgb_to_linear(np.asarray(_ANCHORS[name], dtype=float))
    x = np.clip(np.asarray(x, dtype=float), 0, 1) * (len(a) - 1)
    i = np.minimum(np.floor(x).astype(int), len(a) - 2)
    f = (x - i)[..., None]
    return a[i] * (1 - f) + a[i + 1] * f


def _lin(c):
    return srgb_to_linear(np.asarray(c, dtype=float))


def _sym(x, q=98.0):
    s = float(np.percentile(np.abs(x), q)) or 1.0
    return 0.5 + 0.5 * np.clip(x / s, -1, 1)


def _soft(col, k=0.12):
    """Lift a colour map toward white so lighting and ink stay legible."""
    return k + (1 - k) * col


_SPHERE: tuple | None = None


def sphere_mesh(center, radius: float, color, name: str = "marker") -> Mesh:
    global _SPHERE
    if _SPHERE is None:
        H = icosphere_hierarchy(2)
        _SPHERE = (H.vertices[: H.counts[2]].copy(), H.faces[2].copy())
    U, F = _SPHERE
    return Mesh(np.asarray(center) + radius * U, F, np.tile(np.asarray(color, float), (len(U), 1)),
                name=name, material="ink")


def _resample(P: np.ndarray, h: float) -> np.ndarray:
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    keep = np.concatenate([[True], seg > 1e-9])
    P = P[keep]
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))])
    if s[-1] < 2 * h:
        return P[[0, -1]] if len(P) > 1 else P
    t = np.linspace(0, s[-1], max(3, int(s[-1] / h) + 1))
    return np.stack([np.interp(t, s, P[:, k]) for k in range(3)], 1)


def curve_mesh(P: np.ndarray, radius: float, color, name: str = "curve") -> Mesh | None:
    """A thin tube along a polyline (rotation-minimising frames)."""
    P = _resample(np.asarray(P, float), 0.8 * radius)
    if len(P) < 3:
        return None
    return tube_mesh(P, radius, color, n_around=7, name=name)


def trace_line_field(X, N, D, seeds, h, n_steps, max_turn_deg=35.0):
    """Integral curves of a sign-free direction field D (per vertex) through ``seeds``.

    Explicit midpoint steps; the direction at a point is the inverse-distance
    blend of the three nearest vertex directions, signs aligned with the
    current heading; points are projected back to the surface after every
    step.  A curve stops at a sharp turn (near a singularity).  Returns one
    polyline per seed (backward branch reversed + forward branch).
    """
    tree = cKDTree(X)
    cos_max = np.cos(np.deg2rad(max_turn_deg))

    def direction(P, heading):
        dist, idx = tree.query(P, k=3)
        w = 1.0 / (dist + 1e-6)
        Dk = D[idx]
        s = np.sign(np.einsum("mkc,mc->mk", Dk, heading))
        s[s == 0] = 1.0
        d = (w[..., None] * s[..., None] * Dk).sum(1)
        nn = N[idx[:, 0]]
        d -= np.einsum("ij,ij->i", d, nn)[:, None] * nn
        return d / np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-12)

    def project(P):
        _, j = tree.query(P)
        return P - np.einsum("ij,ij->i", P - X[j], N[j])[:, None] * N[j]

    _, j0 = tree.query(seeds)
    branches = []
    for sgn in (1.0, -1.0):
        P = seeds.copy()
        head = sgn * D[j0]
        alive = np.ones(len(P), dtype=bool)
        hist, ok = [P.copy()], [alive.copy()]
        for _ in range(n_steps):
            d1 = direction(P, head)
            d2 = direction(project(P + 0.5 * h * d1), d1)
            alive &= np.einsum("ij,ij->i", d2, head) > cos_max
            P = np.where(alive[:, None], project(P + h * d2), P)
            head = np.where(alive[:, None], d2, head)
            hist.append(P.copy())
            ok.append(alive.copy())
        branches.append((np.stack(hist, 1), np.stack(ok, 1)))
    out = []
    (Pf, of), (Pb, ob) = branches
    for i in range(len(seeds)):
        nf, nb = int(of[i].sum()), int(ob[i].sum())
        out.append(np.concatenate([Pb[i, :nb][::-1], Pf[i, 1:nf]]))
    return out


def _evenly_spaced(lines, dsep: float, max_lines: int):
    """Greedy selection of streamlines (longest first) that keep a separation ``dsep``.

    A simplified Jobard–Lefer: a candidate is cut where it comes closer than
    ``dsep`` to an accepted line and kept if a long enough piece survives.
    """
    acc, pts = [], np.zeros((0, 3))
    tree = None
    for P in sorted(lines, key=len, reverse=True):
        if len(acc) >= max_lines:
            break
        if tree is not None:
            far = tree.query(P)[0] > dsep
            # longest run of points far from everything accepted so far
            best, cur, start, bs = 0, 0, 0, 0
            for i, ok in enumerate(far):
                cur = cur + 1 if ok else 0
                if cur == 1:
                    start = i
                if cur > best:
                    best, bs = cur, start
            P = P[bs:bs + best]
        if len(P) < 12:
            continue
        acc.append(P)
        pts = np.vstack([pts, P])
        tree = cKDTree(pts)
    return acc


def sphere_to_surface(H, level: int, X: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Push points of the parameter sphere through the (piecewise-linear) shape map."""
    U = H.vertices[: H.counts[level]]
    F = H.faces[level]
    q = normalize(np.atleast_2d(q))
    cen = normalize(U[F].mean(1))
    _, cand = cKDTree(cen).query(q, k=6)
    out = np.zeros((len(q), 3))
    for i in range(len(q)):
        for f in cand[i]:
            a, b, c = U[F[f]]
            # ray from the origin along q: q·t = a + s(b − a) + r(c − a)
            M = np.stack([q[i], a - b, a - c], 1)
            try:
                t, s, r = np.linalg.solve(M, a)
            except np.linalg.LinAlgError:
                continue
            if t > 0 and s >= -1e-9 and r >= -1e-9 and s + r <= 1 + 1e-9:
                out[i] = (1 - s - r) * X[F[f, 0]] + s * X[F[f, 1]] + r * X[F[f, 2]]
                break
        else:
            out[i] = X[F[cand[i, 0]]].mean(0)
    return out


def _parts(pot):
    ex = pot.tuber.extras
    H = ex["hierarchy"]
    lv5, lv6, lv = ex["levels"]
    return ex, H, lv5, lv6, lv, H.counts[lv5], H.counts[lv6]


def _recolor(pot, col, name="tuber") -> Mesh:
    t = pot.tuber
    return Mesh(t.vertices, t.faces, np.clip(col, 0, 1), name=name, material="skin")


# ----------------------------------------------------------------------------------------
# views
# ----------------------------------------------------------------------------------------

def conformal_view(pot, cells: int = 24):
    """Isothermal coordinates of the uniformising map: squares stay squares."""
    if pot.uv is None:
        raise ValueError("generate with conformal_uv=True")
    X, F = pot.tuber.vertices, pot.tuber.faces
    S = normalize(pot.uv)
    north = S[pot.eyes[0].vertex]
    east = S[int(np.argmax(X[:, 1]))]
    e1 = normalize(east - (east @ north) * north)
    e2 = np.cross(north, e1)
    theta = np.arccos(np.clip(S @ north, -1, 1))
    phi = np.arctan2(S @ e2, S @ e1)
    merc = np.log(np.tan(0.5 * np.clip(theta, 1e-6, np.pi - 1e-6)))       # (φ, merc) isothermal
    oX, oS = MeshOperators(X, F), MeshOperators(S, F)
    u = 0.5 * np.log((oX.mass / oX.mass.sum()) / (oS.mass / oS.mass.sum()))  # g = e^{2u} g_S²
    col = _soft(colormap("coolwarm", _sym(u)), 0.10)
    step = 2 * np.pi / cells
    weight = smoothstep(0.05, 0.22, theta) * smoothstep(0.05, 0.22, np.pi - theta)
    ov = Overlay(field=phi, step=step, period=2 * np.pi, field2=merc, step2=step, weight=weight, contrast=0.42)
    L = pot.stats["length_mm"]
    south = int(np.argmin(S @ north))
    marks = [sphere_mesh(X[pot.eyes[0].vertex], 0.012 * L, _lin((0.95, 0.80, 0.20))),
             sphere_mesh(X[south], 0.012 * L, _lin((0.25, 0.25, 0.28)))]
    info = dict(conformal_factor_min=float(u.min()), conformal_factor_max=float(u.max()),
                dilatation=pot.stats.get("qc_dilatation_mean"), naive=pot.stats.get("qc_naive_mean"),
                flipped=pot.stats.get("conformal_flipped_faces"))
    return [_recolor(pot, col), *marks], [ov], info


def geodesic_view(pot):
    """Heat-method distance from the apical bud and the steepest-descent geodesics from every eye."""
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    X, F = pot.tuber.vertices, pot.tuber.faces
    L = pot.stats["length_mm"]
    d6 = ex["apex_distance"]
    d = H.prolong(d6, lv6)
    col = _soft(colormap("viridis", d / d.max()), 0.10)
    ov = Overlay(field=d, step=L / 28, width=1.0, opacity=0.6)
    F6 = H.faces[lv6]
    ops6 = MeshOperators(X[:n6], F6)
    g = ops6.vertex_gradient(d6)
    N6 = ops6.vertex_normal
    D = -normalize(g)
    eyes = [e for e in pot.eyes if not e.is_apical]
    seeds = np.array([X[e.vertex] for e in eyes])
    h = 0.004 * L
    paths = trace_line_field(X[:n6], N6, D, seeds, h, int(1.6 * L / h), max_turn_deg=60)
    apex = X[pot.eyes[0].vertex]
    tree6 = cKDTree(X[:n6])
    meshes = [_recolor(pot, col)]
    for e, P in zip(eyes, paths):
        # keep the descending branch only (it starts at the eye and heads to the apex)
        k = int(np.argmin(np.linalg.norm(P - X[e.vertex], axis=1)))
        Q = P[k:]
        stop = np.nonzero(np.linalg.norm(Q - apex, axis=1) < 0.02 * L)[0]
        Q = Q[: stop[0] + 1] if len(stop) else Q
        m = curve_mesh(Q + 0.0015 * L * N6[tree6.query(Q)[1]], 0.0028 * L, _lin((0.98, 0.98, 0.98)), name="geodesic")
        if m is not None:
            meshes.append(m)
    for e in pot.eyes:
        meshes.append(sphere_mesh(X[e.vertex], (0.016 if e.is_apical else 0.009) * L,
                                  _lin((0.98, 0.78, 0.20)) if e.is_apical else _lin((0.95, 0.95, 0.95))))
    dist = [e.apex_distance for e in pot.eyes if not e.is_apical]
    info = dict(max_distance_mm=float(d.max()), mean_eye_distance_mm=float(np.mean(dist)) if dist else 0.0)
    return meshes, [ov], info


def _nearest_normals(X, N, Q):
    _, j = cKDTree(X).query(Q)
    return N[j]


def logmap_view(pot):
    """Geodesic polar coordinates (log maps by the Vector Heat Method) at every eye."""
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    X, F = pot.tuber.vertices, pot.tuber.faces
    L = pot.stats["length_mm"]
    F6 = H.faces[lv6]
    ops6 = MeshOperators(X[:n6], F6)
    iops6 = IntrinsicOperators(X[:n6], F6)
    heat = HeatGeodesics(iops6)
    conn = Connection(iops6)
    N6 = ops6.vertex_normal
    gt = ops6.vertex_gradient(0.5 * (1.0 + H.vertices[:n6, 0]))
    best = np.full(n6, np.inf)
    ang = np.zeros(n6)
    owner = np.zeros(n6, dtype=int)
    for k, e in enumerate(pot.eyes):
        v = e.vertex
        toward = gt[v] if np.linalg.norm(gt[v]) > 1e-9 else tangent_frame(N6[v], np.array([0.0, 0, 1]))[0]
        ref = conn.extrinsic_to_angle(v, toward, N6[v])
        dist = heat.distance([v])
        lg = conn.log_map(v, ref, dist)
        take = dist < best
        best[take], ang[take], owner[take] = dist[take], np.angle(lg[take]), k
    P = np.array([X[e.vertex] for e in pot.eyes])
    nn = cKDTree(P).query(P, k=2)[0][:, 1]
    R = np.minimum(0.11 * L, 0.5 * nn)[owner]
    rn = best / R
    # prolong to the fine mesh (angles through their unit vectors)
    rn_f = H.prolong(rn, lv6)
    ang_f = np.angle(H.prolong(np.cos(ang), lv6) + 1j * H.prolong(np.sin(ang), lv6))
    inside = 1.0 - smoothstep(0.96, 1.04, rn_f)
    base = 0.55 * CLAY + 0.45 * pot.tuber.colors
    tint = _soft(colormap("twilight", (ang_f + np.pi) / (2 * np.pi)), 0.25)
    col = base * (1 - 0.8 * inside[:, None]) + tint * (0.8 * inside[:, None])
    fade_c = inside * smoothstep(0.05, 0.12, rn_f)
    ovs = [
        Overlay(field=rn_f, step=0.2, weight=fade_c, width=1.0, opacity=0.85),
        Overlay(field=ang_f, step=2 * np.pi / 12, period=2 * np.pi, weight=inside * smoothstep(0.15, 0.32, rn_f),
                width=0.9, opacity=0.8),
        Overlay(field=ang_f, step=2 * np.pi, period=2 * np.pi, weight=inside * smoothstep(0.02, 0.08, rn_f),
                color=tuple(_lin((0.75, 0.05, 0.05))), width=2.4, opacity=1.0),
    ]
    info = dict(charts=len(pot.eyes), chart_radius_mm=float(np.median(np.minimum(0.11 * L, 0.5 * nn))))
    return [_recolor(pot, col)], ovs, info


def morse_view(pot):
    """The lump field, its isolines and its PL critical points (Banchoff 1967)."""
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    X = pot.tuber.vertices
    L = pot.stats["length_mm"]
    f5 = ex["lumps5"]
    f = H.prolong(f5, lv5)
    conn = Connection(MeshOperators(X[:n5], H.faces[lv5]), factorize=False)
    bi = banchoff_indices(conn, f5)
    ring, val = conn.ring, conn.valence
    valid = np.arange(ring.shape[1])[None, :] < val[:, None]
    nbf = f5[np.where(ring >= 0, ring, 0)]
    is_max = (bi == 1) & np.all((nbf < f5[:, None]) | ~valid, axis=1)
    is_min = (bi == 1) & ~is_max
    col = _soft(colormap("coolwarm", _sym(f)), 0.10)
    span = np.percentile(f, 99) - np.percentile(f, 1)
    ov = Overlay(field=f, step=span / 14, width=0.9, opacity=0.55)
    N = pot.tuber.normals
    r = 0.011 * L
    meshes = [_recolor(pot, col)]
    for v in np.nonzero(bi != 0)[0]:
        c = (0.80, 0.10, 0.08) if is_max[v] else (0.10, 0.25, 0.80) if is_min[v] else \
            (0.98, 0.84, 0.15) if bi[v] == -1 else (0.70, 0.10, 0.75)
        meshes.append(sphere_mesh(X[v] + 0.4 * r * N[v], r, _lin(c)))
    info = dict(maxima=int(is_max.sum()), minima=int(is_min.sum()), saddles=int((bi == -1).sum()),
                monkey_saddles=int((bi < -1).sum()), index_sum=int(bi.sum()))
    return meshes, [ov], info


def umbilics_view(pot, n_lines: int = 46, smoothing: float = 0.035):
    """Lines of curvature and umbilics of the smooth body (before relief).

    The principal line field ``q = (κ₁ − κ₂) e^{2iθ}`` is smoothed by one
    implicit heat step of the n = 2 connection Laplacian (Knöppel et al.
    2013), its singularities are the umbilics; their indices are ±½ and
    sum to χ = 2 (Poincaré–Hopf for line fields).
    """
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    Xb, F6 = ex["body"].copy(), H.faces[lv6]
    Xb[:, :2] -= 0.5 * (Xb[:, :2].min(0) + Xb[:, :2].max(0))     # rest the body on the table
    Xb[:, 2] -= Xb[:, 2].min()
    L = float(np.ptp(Xb[:, 0]))
    ops = MeshOperators(Xb, F6)
    N = ops.vertex_normal
    conn = Connection(ops, factorize=False)
    z, ind, (k1, k2) = curvature_line_field(conn, smoothing * L)
    e, fb = conn.tangent_basis(N)
    psi = 0.5 * np.angle(z)
    D1 = np.cos(psi)[:, None] * e + np.sin(psi)[:, None] * fb
    D2 = np.cross(N, D1)
    aniso = (k1 - k2) / np.maximum(np.abs(k1) + np.abs(k2), 1e-12)
    col = _soft(colormap("magma", 0.15 + 0.85 * np.sqrt(np.clip(aniso, 0, 1))), 0.25)
    body = Mesh(Xb, F6, col, name="body", material="skin")
    rng = np.random.default_rng(1)
    seeds = sample_elimination(Xb, F6, 3 * n_lines, rng)
    h = 0.004 * L
    meshes = [body]
    treeb = cKDTree(Xb)
    for D, color in ((D1, (0.98, 0.98, 0.98)), (D2, (0.12, 0.62, 0.85))):
        lines = trace_line_field(Xb, N, D, seeds, h, int(0.9 * L / h))
        for P in _evenly_spaced(lines, 0.045 * L, n_lines):
            m = curve_mesh(P + 0.0012 * L * N[treeb.query(P)[1]], 0.0019 * L, _lin(color), "line_of_curvature")
            if m is not None:
                meshes.append(m)
    sing = np.nonzero(ind != 0)[0]
    cen = Xb[F6[sing]].mean(1)
    nf = normalize(np.cross(Xb[F6[sing, 1]] - Xb[F6[sing, 0]], Xb[F6[sing, 2]] - Xb[F6[sing, 0]]))
    for p_, n_, k in zip(cen, nf, ind[sing]):
        meshes.append(sphere_mesh(p_ + 0.006 * L * n_, 0.013 * L,
                                  _lin((0.98, 0.55, 0.10)) if k > 0 else _lin((0.20, 0.45, 0.95))))
    info = dict(umbilics=int(len(sing)), positive=int((ind > 0).sum()), negative=int((ind < 0).sum()),
                index_sum=float(ind.sum()), willmore_macro=pot.stats.get("willmore_macro"))
    return meshes, [], info


def gauss_view(pot, smoothing: float = 0.03):
    """Gaussian curvature at the scale of the lumps, with its zero set (the parabolic curves).

    K is the angle defect density of the level-5 surface, smoothed by one
    implicit heat step on its intrinsic Delaunay triangulation (a positive
    kernel, so no ringing); the total curvature reported is the exact sum of the
    angle defects of the full-resolution tuber, 2πχ = 4π.
    """
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    X = pot.tuber.vertices
    L = pot.stats["length_mm"]
    ops5 = MeshOperators(X[:n5], H.faces[lv5])
    iops5 = IntrinsicOperators(X[:n5], H.faces[lv5])
    A = (iops5.M + (smoothing * L) ** 2 * iops5.L).tocsc()
    K = H.prolong(spla.splu(A).solve(ops5.angle_defect()), lv5)
    k0 = 2.0 * float(np.median(np.abs(K))) or 1.0
    col = _soft(colormap("coolwarm", 0.5 + 0.5 * np.tanh(K / k0)), 0.10)
    ov = Overlay(field=K, step=1e9, width=1.5, opacity=0.9)   # isoline K = 0 only
    info = dict(total_curvature=pot.stats["gauss_bonnet_total_curvature"], two_pi_chi=4 * np.pi,
                elliptic_area_fraction=float((ops5.mass * (K[:n5] > 0)).sum() / ops5.mass.sum()))
    return [_recolor(pot, col)], [ov], info


def phyllotaxis_view(pot, per_internode: int = 48):
    """The generative spiral (golden-angle helix of the compressed stem) through the eyes."""
    ex, H, lv5, lv6, lv, n5, n6 = _parts(pot)
    X = pot.tuber.vertices
    L = pot.stats["length_mm"]
    eyes = sorted(pot.eyes, key=lambda e: e.node)        # node 1 … N−1, then the apical eye N
    psi = np.deg2rad(pot.params.divergence_deg)
    ts, azs = [], []
    for a, b in zip(eyes[:-1], eyes[1:]):
        d_az = (b.azimuth - a.azimuth - psi + np.pi) % (2 * np.pi) - np.pi + psi
        s = np.linspace(0, 1, per_internode, endpoint=False)
        ts.append(a.t + (b.t - a.t) * s)
        azs.append(a.azimuth + d_az * s)
    t = np.concatenate(ts + [[eyes[-1].t]])
    az = np.concatenate(azs + [[azs[-1][-1]]])
    x = 2 * t - 1
    rho = np.sqrt(np.clip(1 - x * x, 0, None))
    Q = np.stack([x, rho * np.cos(az), rho * np.sin(az)], 1)
    P = sphere_to_surface(H, lv, X, Q)
    Nt = pot.tuber.normals
    P = P + 0.002 * L * _nearest_normals(X, Nt, P)
    col = 0.6 * CLAY + 0.4 * pot.tuber.colors
    meshes = [_recolor(pot, col)]
    m = curve_mesh(P, 0.0035 * L, _lin((0.85, 0.62, 0.10)), "genetic_spiral")
    if m is not None:
        meshes.append(m)
    nE = len(eyes)
    for e in eyes:
        c = colormap("viridis", (e.node - 1) / max(nE - 1, 1))
        meshes.append(sphere_mesh(X[e.vertex] + 0.004 * L * Nt[e.vertex],
                                  (0.016 if e.is_apical else 0.011) * L, c))
    info = dict(eyes=nE, divergence_deg=pot.params.divergence_deg, internode_gamma=pot.params.internode_gamma)
    return meshes, [], info


def fracture_view(pot):
    """Areal growth strain (log scale) and the Poisson–Voronoi fracture network it seeds."""
    ex = pot.tuber.extras
    if "strain" not in ex:
        raise ValueError("this potato has no fracture-net russet")
    s = np.log(ex["strain"])
    col = _soft(colormap("magma", (s - s.min()) / max(np.ptp(s), 1e-9)), 0.2)
    col = col * (1 - 0.75 * np.clip(ex["russet"], 0, 1))[:, None]
    info = dict(strain_min=float(np.exp(s.min())), strain_max=float(np.exp(s.max())),
                seeds=pot.stats.get("fracture_seeds"))
    return [_recolor(pot, col)], [], info


VIEWS = {
    "conformal": conformal_view,
    "geodesic": geodesic_view,
    "logmap": logmap_view,
    "morse": morse_view,
    "umbilics": umbilics_view,
    "gauss": gauss_view,
    "phyllotaxis": phyllotaxis_view,
    "fracture": fracture_view,
}
