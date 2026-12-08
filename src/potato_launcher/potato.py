"""The generative pipeline: from a point of the shape space to a potato.

    θ ~ law of the cultivar ──(retraction onto Θ)──▶ admissible shape parameters
    S² ──(shape formula X_θ: profile, twist, axis from its natural equation)──▶ embedded body
       (with a Gaussian random sphere in the radial map: the individual's irregularity)
       ──(flow of a random RKHS vector field: a diffeomorphism of ℝ³)──▶ asymmetric tuber
       ──(SPDE Matérn normal relief)──▶ lumpy tuber
       ──(flows of compactly supported growth fields)──▶ knobs and fingers at eyes
       ──(eye relief in log-map charts from the Vector Heat Method)──▶ eyes, eyebrows, buds
       ──(Poisson–Voronoi fracture, blue-noise lenticels)──▶ skin
       ──(least potential energy on the convex hull)──▶ resting pose on the table
       ──(conformalised mean curvature flow + Möbius normalisation)──▶ texture coordinates

Every stage is documented in docs/MATH.md; the invariants that must hold
(embedding certificate, Gauss–Bonnet, Poincaré–Hopf, Banchoff, Liouville,
injectivity) are recomputed for every potato and reported in ``Potato.stats``.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field, fields

import numpy as np
from scipy.spatial import ConvexHull, cKDTree

from .conformal import conformal_sphere, quasiconformal_dilatation
from .connection import Connection, banchoff_indices
from .dec import HeatGeodesics, MeshOperators, SPDSolver, principal_curvatures, tangent_frame
from .flow import flow, growth_source, random_rkhs_field
from .intrinsic import IntrinsicOperators, IntrinsicTriangulation, patch_log_map
from .mesh import Mesh, icosphere_hierarchy, normalize, vertex_normals
from .morphospace import SHAPES, Shape, classify, descriptors, embed_certified, sample, sample_mixture
from .random_fields import MaternSampler, gaussian_random_sphere
from .shape import admissible_offset, soft_bump
from .skin import gray_scott, inhomogeneous_poisson, sample_elimination, smoothstep, srgb_to_linear, voronoi_fracture
from .varieties import VARIETIES

__all__ = ["PotatoParams", "Eye", "Potato", "generate"]

POTATO_DENSITY = 1.08e-3  # g / mm³  (specific gravity of potato tubers ≈ 1.06–1.10)


@dataclass
class PotatoParams:
    variety: str = "custom"
    seed: int = 0
    detail: int = 7               # icosphere level of the tuber (7 → 163,842 vertices)
    variation: float = 1.0        # scale of the per-seed jitter of the macro parameters

    # macro shape: the mean θ of the shape formula (see morphospace.Shape) -------
    length: float = 100.0         # mm, arc length of the axis (heel → apex)
    width_ratio: float = 0.62     # W / L
    flatness: float = 0.84        # T / W
    bluntness: float = 2.3        # p ≥ 2: exponent of the ends
    egg: float = 0.06             # Legendre P₁: > 0 the apical (rose) end is broader
    spindle: float = 0.0          # Legendre P₂: < 0 pointed ends, > 0 square shoulders
    club: float = 0.0             # Legendre P₃: < 0 with egg > 0, a slender handle and a broad head
    necks: int = 0                # constrictions (concertina)
    neck_depth: float = 0.0
    bend: float = 0.08            # total turning of the axis (rad)
    sickle: float = 0.0           # extra turning ramping up toward the apex (clothoid)
    coil: float = 0.0             # rotation of the bending plane along the axis (torsion × length)
    twist: float = 0.10           # rotation of the cross-section along the axis (rad)
    plane: float = 0.0            # azimuth of the bending plane
    shape_class: str = ""         # CIP class whose mean shape was used ("" = the variety's own)
    grs_sigma: float = 0.03       # Gaussian random sphere: std of log-radius
    grs_lmin: int = 3             # l = 2 (the quadrupole, an ellipsoid) is θ's W/L and T/W: left out
    grs_lmax: int = 6
    grs_index: float = 4.0        # angular power spectrum c_l ∝ l^-index
    warp: float = 0.035           # RMS speed of the random RKHS field (fraction of length)
    warp_width: float = 0.32      # Gaussian kernel width (fraction of length)

    # relief, as fractions of the length ---------------------------------------
    lump_amp: float = 0.010
    lump_range: float = 0.40
    undulation_amp: float = 0.0025
    undulation_range: float = 0.10
    micro_amp: float = 0.0004
    micro_range: float = 0.02

    # secondary growth ----------------------------------------------------------
    knobbiness: float = 0.0       # probability scale of a knob at an eye
    knob_size: float = 0.10       # knob radius / length
    fingers: int = 0              # digitate outgrowths (tip growth from eyes)
    finger_size: float = 0.075    # finger radius / length
    finger_length: float = 0.24   # finger length / length

    # eyes ----------------------------------------------------------------------
    n_eyes: int = 12
    divergence_deg: float = 137.50776   # golden angle
    internode_gamma: float = 1.6        # > 1 compresses internodes toward the apex
    eye_radius: float = 0.018
    eye_depth: float = 0.009
    brow_height: float = 0.004
    eye_elongation: float = 1.5

    # skin (sRGB colours) ---------------------------------------------------------
    skin_color: tuple = (0.75, 0.60, 0.40)
    skin_color2: tuple = (0.70, 0.55, 0.38)
    eye_color: tuple = (0.50, 0.35, 0.25)
    russet: float = 0.0           # strength of the russet fracture net
    russet_model: str = "fracture"  # 'fracture' (Poisson–Voronoi) or 'turing' (Gray–Scott)
    russet_cell: float = 2.6      # mm, mean crack spacing
    russet_relief: float = 0.06   # mm, depth of fissures
    lenticel_density: float = 1.0  # per cm²
    lenticel_color: tuple = (0.90, 0.80, 0.60)
    lenticel_strength: float = 0.45
    mottling: float = 0.08
    dirt: float = 0.2
    greening: float = 0.0

    # extras ----------------------------------------------------------------------
    conformal_uv: bool = True     # compute the uniformising map for texture coordinates
    analysis: bool = True         # verify the index theorems on every potato

    @classmethod
    def preset(cls, variety: str, shape: str | None = None, **overrides) -> "PotatoParams":
        """A cultivar's parameters; ``shape`` replaces its mean shape by a CIP class (the skin stays)."""
        if variety not in VARIETIES:
            raise KeyError(f"unknown variety {variety!r}; choose from {sorted(VARIETIES)}")
        kw = dict(VARIETIES[variety])
        if shape:
            if shape not in SHAPES:
                raise KeyError(f"unknown shape {shape!r}; choose from {list(SHAPES)}")
            kw.update(SHAPES[shape].to_dict(), shape_class=shape)
        kw.update({k: v for k, v in overrides.items() if v is not None})
        return cls(variety=variety, **kw)

    @classmethod
    def random(cls, seed: int = 0, temperature: float = 1.0, spread: float = 1.0, variety: str | None = None,
               **overrides) -> "PotatoParams":
        """A potato drawn from the whole law, with nothing chosen by hand.

        A CIP class c from the mixture (its weights tempered by
        ``temperature``: 1 the mixture itself, ``math.inf`` every class equally
        often), the individual θ from that class's law with ``spread``, and a
        cultivar skin uniformly at random (or ``variety``).  Deterministic in
        ``seed``, which also seeds every later stage of :func:`generate`.
        """
        rng = np.random.default_rng(np.random.SeedSequence([int(seed), 0x7475]))   # its own stream
        skins = sorted(VARIETIES)
        drawn = skins[int(rng.integers(len(skins)))]            # always drawn, so a chosen skin leaves θ as it is
        skin = variety or drawn
        if skin not in VARIETIES:
            raise KeyError(f"unknown variety {skin!r}; choose from {skins}")
        c, sh = sample_mixture(rng, spread=spread, temperature=temperature)
        kw = dict(VARIETIES[skin])
        kw.update(sh.to_dict(), shape_class=c, variation=0.0)   # θ is drawn already; generate only projects
        kw.update({k: v for k, v in overrides.items() if v is not None})
        return cls(variety=skin, seed=int(seed), **kw)

    def to_dict(self) -> dict:
        return {f.name: getattr(self, f.name) for f in fields(self)}


@dataclass
class Eye:
    node: int
    t: float                      # axial coordinate, 0 = heel (stolon end), 1 = apex (rose end)
    azimuth: float
    direction: np.ndarray         # on the parameter sphere
    is_apical: bool = False
    vertex: int = -1
    radius: float = 0.0
    depth: float = 0.0
    brow: float = 0.0
    elongation: float = 1.5
    knob_height: float = 0.0
    knob_radius: float = 0.0
    position: np.ndarray | None = None
    normal: np.ndarray | None = None
    apex_distance: float = 0.0
    finger_length: float = 0.0


@dataclass
class Potato:
    params: PotatoParams
    tuber: Mesh
    eyes: list[Eye]
    shape: dict                           # the individual θ, its embedding certificate and descriptors
    stats: dict
    uv: np.ndarray | None = None          # (n, 3) conformal image on S² (per tuber vertex)
    timings: dict = field(default_factory=dict)

    @property
    def meshes(self) -> list[Mesh]:
        return [self.tuber]


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def phyllotactic_eyes(n_eyes: int, divergence_deg: float, gamma: float, rng: np.random.Generator) -> list[Eye]:
    """Eyes are axillary buds of a compressed stem: a generative spiral.

    Node k (k = 1..N−1) sits at azimuth φ_k = φ₀ + k·ψ (ψ = divergence angle)
    and axial height t_k = t₀ + (1 − t₀)(1 − (1 − k/N)^γ): internodes shrink
    toward the apex, so eyes crowd at the rose end.  On the unit sphere the
    axial map x = 2t − 1 is area preserving (Archimedes' hat-box theorem), so
    equal steps in t are equal areas of the parameter sphere.
    """
    psi = np.deg2rad(divergence_deg)
    phi0 = rng.uniform(0, 2 * np.pi)
    t0 = 0.10
    eyes = [Eye(node=n_eyes, t=1.0, azimuth=0.0, direction=np.array([1.0, 0.0, 0.0]), is_apical=True)]
    for k in range(1, n_eyes):
        u = k / n_eyes
        t = t0 + (1 - t0) * (1 - (1 - u) ** gamma) + rng.normal(0, 0.012)
        t = float(np.clip(t, 0.06, 0.975))
        az = phi0 + k * psi + rng.normal(0, np.deg2rad(6))
        x = 2 * t - 1
        rho = np.sqrt(max(0.0, 1 - x * x))
        d = np.array([x, rho * np.cos(az), rho * np.sin(az)])
        eyes.append(Eye(node=k, t=t, azimuth=float(az % (2 * np.pi)), direction=d))
    return eyes


def resting_pose(X: np.ndarray, F: np.ndarray, heel: int, apex: int):
    """The rigid motion that lays a body on the table z = 0 in its stable position of least energy.

    A rigid body on a plane touches it with a face of its convex hull, and the
    potential energy is the height of the centre of mass above that face.  The
    face nearest to the centre of mass c gives the global minimum, and it is a
    stable equilibrium: the foot of the perpendicular from c lies inside that
    face (otherwise the segment to it would cross a nearer face plane).  The
    body is then turned about the vertical so that the heel → apex chord points
    along +x, centred in x, y and lifted to z ≥ 0.  Returns (R, t): X ↦ X Rᵀ + t.
    """
    a, b, c_ = X[F[:, 0]], X[F[:, 1]], X[F[:, 2]]
    vol = np.einsum("ij,ij->i", a, np.cross(b, c_)) / 6.0
    com = (vol[:, None] * (a + b + c_)).sum(0) / (4.0 * vol.sum())
    eq = ConvexHull(X).equations                       # n·x + d ≤ 0 inside, |n| = 1
    k = int(np.argmin(-(eq[:, :3] @ com + eq[:, 3])))
    n = eq[k, :3]
    down = np.array([0.0, 0.0, -1.0])
    v, cth = np.cross(n, down), float(n @ down)
    if np.linalg.norm(v) < 1e-12:
        R = np.eye(3) if cth > 0 else np.diag([1.0, -1.0, -1.0])
    else:
        Vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        R = np.eye(3) + Vx + Vx @ Vx / (1.0 + cth)     # the rotation taking n to −e_z
    d = (X[apex] - X[heel]) @ R.T
    phi = -np.arctan2(d[1], d[0])
    Rz = np.array([[np.cos(phi), -np.sin(phi), 0.0], [np.sin(phi), np.cos(phi), 0.0], [0.0, 0.0, 1.0]])
    R = Rz @ R
    Y = X @ R.T
    t = np.array([-0.5 * (Y[:, 0].min() + Y[:, 0].max()), -0.5 * (Y[:, 1].min() + Y[:, 1].max()), -Y[:, 2].min()])
    return R, t


def _grow(X: np.ndarray, center: np.ndarray, normal: np.ndarray, radius: float, height: float) -> None:
    """Apply the time-1 flow of one growth source in place (only points in its support move)."""
    fld = growth_source(center, normal, radius, height)
    near = np.nonzero(np.sum((X - fld.centers[0]) ** 2, 1) < (fld.widths[0] * 1.01) ** 2)[0]
    X[near] = flow(X[near], fld)                    # the field vanishes outside its support


def _diffuse(ops: MeshOperators, f: np.ndarray, time_: float) -> np.ndarray:
    """One implicit heat step ``(M + tL) g = M f``: the resolvent of Δ, a low-pass at scale √t.

    Unconditionally stable.  An explicit scheme needs ``t·λ_max(M⁻¹L)`` sub-steps,
    and λ_max blows up on the thin triangles at the tips of slender tubers.
    """
    return SPDSolver(ops.M + time_ * ops.L)(ops.M @ f)


# ---------------------------------------------------------------------------
# the pipeline
# ---------------------------------------------------------------------------

def generate(params: PotatoParams, log=None) -> Potato:
    p = params
    say = log or (lambda *a: None)
    tic = time.perf_counter()
    timings: dict[str, float] = {}

    def lap(name):
        nonlocal tic
        now = time.perf_counter()
        timings[name] = now - tic
        tic = now
        say(f"  {name:<26s} {timings[name]:6.2f}s")

    streams = np.random.SeedSequence(p.seed).spawn(14)
    (rng_shape, rng_grs, rng_warp, rng_lump, rng_und, rng_eyes, rng_knob, rng_micro, rng_skin,
     rng_crack, rng_lent, rng_dirt, rng_finger, _spare) = [np.random.default_rng(s) for s in streams]

    lv = max(4, int(p.detail))
    lv5, lv6 = min(5, lv), min(6, lv)
    H = icosphere_hierarchy(lv)
    U = H.vertices
    F = H.faces[lv]
    n5, n6 = H.counts[lv5], H.counts[lv6]
    F5, F6 = H.faces[lv5], H.faces[lv6]
    stats: dict = {}

    # 1. macro shape: θ from the cultivar's law, then the shape formula X_θ ----------
    #    (the Gaussian random sphere multiplies the radial map; the projection keeps a margin for it,
    #    and if this G still breaks the certificate the axis is straightened on the surface itself)
    sh = sample(Shape.from_params(p), rng_shape, p.variation, margin=1.0 + 3.0 * p.grs_sigma)
    grs = gaussian_random_sphere(U, rng_grs, p.grs_sigma, lmin=p.grs_lmin, lmax=p.grs_lmax,
                                 spectral_index=p.grs_index)
    emb = embed_certified(U, sh, radial=grs)
    sh = emb.shape
    X, x_ax = emb.X, emb.x
    L = sh.length
    cert = emb.certificate
    stats.update(embedding_max_kr=cert.max_kr, embedding_total_curvature=cert.total_curvature,
                 embedding_corollary=cert.corollary, embedding_certified=cert.certified)
    lap("macro: shape formula")

    # 1b. random diffeomorphism: flow of a Gaussian-RKHS vector field ----------
    if p.warp > 0:
        lo, hi = X.min(0) - 0.15 * L, X.max(0) + 0.15 * L
        fld = random_rkhs_field(rng_warp, lo, hi, width=p.warp_width * L, n_side=4)
        v0 = fld(X[:n6])
        fld.push *= p.warp * L / np.sqrt((v0 ** 2).sum(1).mean())
        X = flow(X, fld)
    X_body = X[:n6].copy()                                  # the smooth body, kept for the analysis views
    stats["willmore_macro"] = MeshOperators(X[:n5], F5).willmore_energy() / (4 * np.pi)
    lap("macro: RKHS diffeomorphism")

    # 2. relief: SPDE Matérn fields computed on coarse levels, prolonged -------
    #    Every operator that is inverted (heat flow, SPDE, transport) lives on the intrinsic Delaunay
    #    triangulation: non-negative cotan weights, hence M-matrices and a discrete maximum principle.
    ops5 = IntrinsicOperators(X[:n5], F5)
    lumps5 = MaternSampler(ops5).sample(rng_lump, p.lump_range * L, nu=3)
    ops6 = IntrinsicOperators(X[:n6], F6)
    und = MaternSampler(ops6).sample(rng_und, p.undulation_range * L, nu=3)
    stats["delaunay_flips_lv6"] = int(ops6.flips)
    Lx = ops6.input.L.tocoo()
    stats["negative_weight_edges_lv6"] = int((Lx.data[Lx.row != Lx.col] > 0).sum() // 2)
    disp = L * (p.lump_amp * H.prolong(lumps5, lv5) + p.undulation_amp * H.prolong(und, lv6))
    k1, k2, _, _ = principal_curvatures(X[:n6], F6)        # of the body: the surface being offset
    k1, k2 = H.prolong(k1, lv6), H.prolong(k2, lv6)
    safe = admissible_offset(disp, k1, k2)
    stats["relief_saturation_max_mm"] = float(np.abs(disp - safe).max())
    stats["relief_min_stretch"] = float(np.minimum(1 + safe * k1, 1 + safe * k2).min())
    X = X + safe[:, None] * vertex_normals(X, F)
    lap("relief: SPDE Matérn")

    # 3. eyes on a phyllotactic spiral ------------------------------------------
    eyes = phyllotactic_eyes(p.n_eyes, p.divergence_deg, p.internode_gamma, rng_eyes)
    tree6 = cKDTree(U[:n6])
    used: set[int] = set()
    for e in eyes:
        _, cand = tree6.query(e.direction, k=4)
        e.vertex = int(next(c for c in np.atleast_1d(cand) if int(c) not in used))
        used.add(e.vertex)
        apical = 1.2 if e.is_apical else 1.0
        e.radius = p.eye_radius * L * (0.85 + 0.3 * e.t) * rng_eyes.uniform(0.85, 1.15) * apical
        e.depth = p.eye_depth * L * (0.75 + 0.5 * e.t) * rng_eyes.uniform(0.8, 1.2) * apical
        e.brow = 0.0 if e.is_apical else p.brow_height * L * rng_eyes.uniform(0.75, 1.25) * (1.1 - 0.4 * e.t)
        e.elongation = p.eye_elongation * rng_eyes.uniform(0.85, 1.15)
    heel_v = int(np.argmin(U[:n6, 0]))
    apex_v = eyes[0].vertex
    lap("eyes: phyllotaxis")

    # 4. secondary growth: flows of compactly supported growth fields (net outward flux ⇒ volume grows) -----
    vol_before = MeshOperators(X, F).volume()
    n_knobs = n_fingers = 0
    if p.knobbiness > 0 or p.fingers > 0:
        N = vertex_normals(X, F)
        t_grad = MeshOperators(X[:n6], F6).vertex_gradient(0.5 * (1.0 + U[:n6, 0]))
        chosen: list[Eye] = []
        for k in rng_finger.permutation(len(eyes)):    # fingers: tip growth from eyes of the apical part
            e = eyes[int(k)]
            if len(chosen) >= p.fingers:
                break
            if not e.is_apical and 0.3 < e.t < 0.95 and all(
                    np.linalg.norm(X[e.vertex] - X[c.vertex]) > 3.2 * p.finger_size * L for c in chosen):
                chosen.append(e)
        for e in chosen:
            v = e.vertex
            g = t_grad[v] if v < n6 else np.zeros(3)
            d = normalize(N[v] + (0.5 * normalize(g) if np.linalg.norm(g) > 1e-12 else 0.0))
            length = p.finger_length * L * rng_finger.uniform(0.7, 1.25)
            radius = p.finger_size * L * rng_finger.uniform(0.85, 1.15)
            steps = 6
            for j in range(steps):                     # each step: one growth source at the current tip
                _grow(X, X[v].copy(), d, radius * (1.0 - 0.25 * j / steps), length / steps)
                d = normalize(d + 0.12 * rng_finger.standard_normal(3))
            e.finger_length = length
            n_fingers += 1
        for e in eyes:
            if any(e is c for c in chosen):
                continue
            if rng_knob.random() < p.knobbiness * (0.3 + 0.7 * e.t ** 1.5):
                e.knob_radius = p.knob_size * L * rng_knob.uniform(0.7, 1.3)
                e.knob_height = e.knob_radius * rng_knob.uniform(0.45, 0.8)
                _grow(X, X[e.vertex].copy(), N[e.vertex], e.knob_radius, 1.8 * e.knob_height)
                n_knobs += 1
    stats["knobs"] = n_knobs
    stats["fingers"] = n_fingers
    stats["growth_volume_cm3"] = (MeshOperators(X, F).volume() - vol_before) / 1000.0
    lap("secondary growth: flows")

    # 5. eye relief in log-map charts ----------------------------------------------
    ops6 = MeshOperators(X[:n6], F6)                       # extrinsic: normals, gradients
    iops6 = IntrinsicOperators(X[:n6], F6)                 # intrinsic Delaunay: coarse heat flow, SPDE
    heat = HeatGeodesics(iops6)
    tri7 = IntrinsicTriangulation(X, F)                    # lengths and angle charts of the finest mesh
    N = vertex_normals(X, F)
    N6 = vertex_normals(X[:n6], F6)
    t_field = 0.5 * (1.0 + U[:, 0])
    gt = ops6.vertex_gradient(t_field[:n6])
    h6 = ops6.mean_edge_length

    def chart(v: int, radius: float, ref_vec: np.ndarray | None):
        """Geodesic polar coordinates of the disk of ``radius`` around ``v``, at full resolution.

        The coarse heat distance picks a geodesic disk 1.6 times larger.  It is
        cut out of the finest mesh and flipped to intrinsic Delaunay, and the
        heat method and the Vector Heat Method run on it with free boundary.
        """
        d = H.prolong(heat.distance([v]), lv6)
        faces = np.nonzero(d[F].max(1) < 1.6 * radius + 2.0 * h6)[0]
        ref = None if ref_vec is None else tri7.chart_angle(X, v, ref_vec, N[v])
        vid, lg, dist = patch_log_map(tri7, faces, v, ref)
        inside = dist < radius
        return vid[inside], (None if lg is None else lg[inside]), dist[inside]
    lap("operators: heat + charts")

    eye_disp = np.zeros(len(X))
    eye_mask = np.zeros(len(X))
    brow_mask = np.zeros(len(X))
    bud_mask = np.zeros(len(X))
    for e in eyes:
        v = e.vertex
        toward_apex = gt[v] if np.linalg.norm(gt[v]) > 1e-9 else tangent_frame(N6[v], np.array([0, 0, 1.0]))[0]
        support = max(2.0 * e.radius * e.elongation, 2.2 * e.radius)
        sel, lg, _ = chart(v, support, toward_apex)    # η + iξ: η toward the apex, ξ = n × η
        if len(sel) == 0:
            continue
        eta, xi = lg.real, lg.imag
        re, el = e.radius, e.elongation
        s_pit = np.sqrt((xi / (re * el)) ** 2 + ((eta - 0.12 * re) / re) ** 2)
        pit = soft_bump(s_pit / 2.0, 3)
        rho_e = np.sqrt((xi / el) ** 2 + eta ** 2)
        theta = np.arctan2(xi, -eta)                    # 0 → toward the heel
        tw = 1.3
        win = np.where(np.abs(theta) < tw, np.cos(0.5 * np.pi * theta / tw) ** 2, 0.0)
        brow = soft_bump((rho_e - 1.3 * re) / (0.5 * re), 2) * win
        bud = soft_bump(np.hypot(xi, eta) / (0.38 * re), 2)
        eye_disp[sel] += -e.depth * pit + e.brow * brow + 0.3 * e.depth * bud
        eye_mask[sel] = np.maximum(eye_mask[sel], soft_bump(s_pit / 1.35, 2))
        brow_mask[sel] = np.maximum(brow_mask[sel], brow * (e.brow > 0))
        bud_mask[sel] = np.maximum(bud_mask[sel], bud)
    rs = 0.018 * L                                       # stolon scar at the heel
    sel, _, ds_ = chart(heel_v, 2.5 * rs, None)
    eye_disp[sel] += (-0.35 * p.eye_depth * L * soft_bump(ds_ / (1.6 * rs), 3)
                      + 0.25 * p.brow_height * L * np.exp(-(((ds_ - rs) / (0.35 * rs)) ** 2))
                      + 0.3 * p.eye_depth * L * soft_bump(ds_ / (0.45 * rs), 2))
    scar_mask = np.zeros(len(X))
    scar_mask[sel] = soft_bump(ds_ / (1.3 * rs), 2)
    X = X + eye_disp[:, None] * N
    lap("eyes: log-map relief")

    # 6. skin ------------------------------------------------------------------------
    opsF = MeshOperators(X, F)
    micro = MaternSampler(IntrinsicOperators(X, F)).sample(rng_micro, p.micro_range * L, nu=3)
    net = np.zeros(len(X))
    if p.russet > 0:
        if p.russet_model == "turing":
            v_rd = gray_scott(opsF, rng_crack, cell_size=p.russet_cell)
            lo_, hi_ = np.percentile(v_rd, [2, 98])
            net = np.clip((v_rd - lo_) / max(hi_ - lo_, 1e-9), 0, 1)
        else:
            # areal growth strain relative to the parameter sphere drives crack intensity
            sphere_ops = MeshOperators(U[:n6], F6)
            strain = (ops6.mass / ops6.mass.sum()) / (sphere_ops.mass / sphere_ops.mass.sum())
            strain = H.prolong(strain, lv6)
            c = p.russet_cell
            warp = np.stack([H.prolong(MaternSampler(iops6).sample(rng_crack, 1.5 * c, nu=1), lv6) for _ in range(3)], 1)
            Xw = X + 0.22 * c * warp
            s1 = inhomogeneous_poisson(X, F, np.sqrt(strain) / (2.2 * c) ** 2, rng_crack)
            s2 = inhomogeneous_poisson(X, F, np.sqrt(strain) / c ** 2, rng_crack)
            net = np.maximum(voronoi_fracture(Xw, s1, 0.16 * c), 0.65 * voronoi_fracture(Xw, s2, 0.10 * c))
            stats["fracture_seeds"] = int(len(s1) + len(s2))
    N = vertex_normals(X, F)
    X = X + (p.micro_amp * L * micro - p.russet * p.russet_relief * net)[:, None] * N
    lap("skin: fracture net + micro")

    # rest on the table: the stable pose of least potential energy
    R_rest, t_rest = resting_pose(X, F, heel_v, apex_v)
    X = X @ R_rest.T + t_rest
    X_body = X_body @ R_rest.T + t_rest
    N = vertex_normals(X, F)
    opsF = MeshOperators(X, F)

    lent = np.zeros(len(X))
    if p.lenticel_density > 0:
        n_l = int(p.lenticel_density * opsF.total_area / 100.0)
        pts = sample_elimination(X, F, n_l, rng_lent)
        if len(pts):
            sizes = 0.0075 * L * rng_lent.uniform(0.6, 1.4, len(pts))
            dist, idx = cKDTree(pts).query(X, k=1)
            lent = soft_bump(dist / sizes[idx], 2)
    lap("skin: lenticels")

    col = _compose_colors(p, H, X, N, opsF, ops5, lv5, n6, F6, lv6, rng_skin, rng_dirt,
                          net, lent, eye_mask, brow_mask, bud_mask, scar_mask)
    tuber = Mesh(X, F, col, name="tuber", material="skin")
    tuber.extras.update(eye_mask=eye_mask, russet=net, lenticel=lent, lumps5=lumps5, hierarchy=H,
                        body=X_body, axial=x_ax, levels=(lv5, lv6, lv))
    if p.russet > 0 and p.russet_model != "turing":
        tuber.extras["strain"] = strain
    lap("skin: colour")

    # 7. geodesic distance from the apical bud ---------------------------------------
    ops6f = MeshOperators(X[:n6], F6)
    iops6f = IntrinsicOperators(X[:n6], F6)
    heat_f = HeatGeodesics(iops6f)
    stats["delaunay_min_weight"] = float(iops6f.tri.edge_cotan_weights().min())
    d_apex = heat_f.distance([apex_v])
    for e in eyes:
        e.position, e.normal = X[e.vertex].copy(), N[e.vertex].copy()
        e.apex_distance = float(d_apex[e.vertex])
    tuber.extras["apex_distance"] = d_apex
    lap("geodesics: heat method")

    # 7b. the shape read back from the body: descriptors and its CIP class --------------
    desc = descriptors(X_body, x_ax[:n6])
    shape_class = classify(desc, knobs=n_knobs, fingers=n_fingers)
    stats.update(shape_class=shape_class, aspect=desc["aspect"])
    shape_info = dict(theta=sh.to_dict(), certificate=cert.to_dict(), descriptors=desc,
                      shape_class=shape_class, intended_class=p.shape_class or None)

    # 8. uniformisation: conformal map to S² -------------------------------------------
    S = None
    if p.conformal_uv:
        S5 = conformal_sphere(X[:n5], F5)
        S = normalize(H.prolong(S5, lv5))
        Kqc, two_u, flipped = quasiconformal_dilatation(X[:n6], normalize(S[:n6]), F6)
        Knaive, _, _ = quasiconformal_dilatation(X[:n6], U[:n6], F6)
        stats.update(
            qc_dilatation_mean=float(Kqc.mean()), qc_dilatation_p95=float(np.percentile(Kqc, 95)),
            qc_naive_mean=float(Knaive.mean()), conformal_flipped_faces=int(flipped.sum()),
            conformal_factor_range=float(two_u.max() - two_u.min()) / 2,
        )
        lap("uniformisation: cMCF")

    # 9. invariants -----------------------------------------------------------------
    stats.update(_geometry_stats(opsF, eyes))
    if p.analysis:
        N6f = vertex_normals(X[:n6], F6)
        conn_f = Connection(ops6f, factorize=False)
        axial = ops6f.vertex_gradient(t_field[:n6])
        ind = conn_f.face_indices(conn_f.field_from_ambient(axial, N6f))
        bi = banchoff_indices(Connection(MeshOperators(X[:n5], F5), factorize=False), lumps5)
        stats.update(
            holonomy_total=float(conn_f.face_holonomy().sum()),
            poincare_hopf_sum=int(ind.sum()),
            poincare_hopf_singularities={int(k): int(c) for k, c in zip(*np.unique(ind[ind != 0], return_counts=True))},
            banchoff_extrema=int((bi == 1).sum()),
            banchoff_saddles=int((bi < 0).sum()),
            banchoff_sum=int(bi.sum()),
        )
        lap("analysis: index theorems")
    return Potato(params=p, tuber=tuber, eyes=eyes, shape=shape_info, stats=stats, uv=S, timings=timings)


def _compose_colors(p, H, X, N, opsF, ops5, lv5, n6, F6, lv6, rng_skin, rng_dirt,
                    net, lent, eye_mask, brow_mask, bud_mask, scar_mask) -> np.ndarray:
    L = float(np.ptp(X[:, 0]))
    m5 = MaternSampler(ops5)
    mottle = H.prolong(m5.sample(rng_skin, 0.25 * L, nu=3), lv5)
    tone = H.prolong(m5.sample(rng_skin, 0.07 * L, nu=1), lv5)
    dirt_noise = H.prolong(m5.sample(rng_dirt, 0.12 * L, nu=1), lv5)
    Hm = _diffuse(IntrinsicOperators(X, opsF.F), opsF.mean_curvature(), (0.004 * L) ** 2)
    cavity = smoothstep(0.0, -0.25, Hm)

    lin = lambda c: srgb_to_linear(np.asarray(c, dtype=float))  # noqa: E731
    c1, c2 = lin(p.skin_color), lin(p.skin_color2)
    col = c1 + (c2 - c1) * smoothstep(-1.4, 1.4, mottle)[:, None]
    col *= (1.0 + p.mottling * tone)[:, None]
    if p.russet > 0:
        fissure = col * np.array([0.74, 0.70, 0.66])
        cork = col * np.array([1.06, 1.05, 1.03])
        w = np.clip(p.russet * net, 0, 1)[:, None]
        col = cork * (1 - w) + fissure * w
    col = col + (lin(p.lenticel_color) - col) * (p.lenticel_strength * lent)[:, None]
    col = col + (lin(p.eye_color) - col) * (0.7 * eye_mask)[:, None]
    col = col * (1.0 + 0.08 * brow_mask)[:, None]
    col = col * (1.0 - 0.35 * bud_mask)[:, None]
    scar_col = lin((0.33, 0.24, 0.16))
    col = col + (scar_col - col) * (0.8 * scar_mask)[:, None]
    if p.greening > 0:
        g_amt = p.greening * smoothstep(0.1, 0.9, N[:, 2])
        col = col + (lin((0.42, 0.50, 0.22)) - col) * (0.6 * g_amt)[:, None]
    if p.dirt > 0:
        soil = lin((0.34, 0.26, 0.19))
        patches = smoothstep(0.8, 2.0, dirt_noise)
        d_amt = np.clip(p.dirt * (0.9 * cavity + 0.5 * patches), 0, 0.85)
        col = col + (soil - col) * d_amt[:, None]
    return np.clip(col, 0, 1)


def _geometry_stats(ops: MeshOperators, eyes: list[Eye]) -> dict:
    V = ops.volume()
    A = ops.total_area
    W = ops.willmore_energy()
    gb = float(ops.angle_defect().sum())
    ext = ops.V.max(0) - ops.V.min(0)
    return {
        "length_mm": float(ext[0]),
        "width_mm": float(ext[1]),
        "thickness_mm": float(ext[2]),
        "volume_cm3": V / 1000.0,
        "mass_g": V * POTATO_DENSITY,
        "surface_area_cm2": A / 100.0,
        "sphericity": float(np.pi ** (1 / 3) * (6 * V) ** (2 / 3) / A),
        "willmore_ratio": W / (4 * np.pi),
        "gauss_bonnet_total_curvature": gb,
        "gauss_bonnet_error": abs(gb - 4 * np.pi),
        "euler_characteristic": int(ops.n - 3 * len(ops.F) // 2 + len(ops.F)),
        "eyes": len(eyes),
        "vertices": int(ops.n),
        "faces": int(len(ops.F)),
    }
