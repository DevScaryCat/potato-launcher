r"""The shape formula: one parametrised family of embedded spheres that holds every potato shape.

A potato shape is a point θ of a parameter space Θ, and the surface is the
explicit map ``X_θ : S² → ℝ³``

    X_θ(u) = γ(s) + m̂(x) R_{τ(x)} ( ½W y N₁(s) + ½T z N₂(s) ),      s = ½L x.

* ``(x, y, z)`` are the coordinates of the point ``ξ(u) = t_p(u) G(u) u``:
  the radial map of the solid ``K_p = {|x|^p + y² + z² ≤ 1}`` (``t_p`` solves
  ``|t u₁|^p + t²(u₂² + u₃²) = 1``), optionally multiplied by a Gaussian random
  sphere ``G > 0`` and renormalised so that ``x ∈ [−1, 1]``.  ``p ≥ 2`` is the
  bluntness of the ends: 2 gives an ellipsoid, larger values square them off.
* ``m̂ = m / max(m ρ_p)`` is the *profile*, with ``ρ_p(x) = (1 − |x|^p)^{1/2}``
  the section radius of ``K_p`` and

      m(x) = exp(ε P₁(x) + ζ P₂(x) + χ P₃(x)) · (1 − δ cos²((k + 1)π(1 + x)/2)).

  ``P₁, P₂, P₃`` are Legendre polynomials (orthogonal on [−1, 1]): ε makes an
  egg (ε > 0: broader at the apex), ζ < 0 points both ends (spindle), ζ > 0
  squares the shoulders, and χ < 0 together with ε > 0 moves the widest
  section toward the apex and thins the heel into a handle (club).  ``k ≥ 1`` constrictions of relative depth ``δ`` sit at
  ``x_j = 2j/(k + 1) − 1`` and cut the body into ``k + 1`` equal lobes.  The
  normalisation makes the width exactly ``W``.
* ``R_τ`` turns the section by ``τ(x) = ½ twist · x``.
* ``γ`` is the axis, a curve of arc length ``L`` solved from its *natural
  equation* in a Bishop (parallel transport) frame ``(T, N₁, N₂)``::

      γ' = T,   T' = k₁N₁ + k₂N₂,   N₁' = −k₁T,   N₂' = −k₂T,
      k₁ + i k₂ = κ(ŝ) e^{iψ(ŝ)},   κ = (β + σ(1 + ŝ)) / L,   ψ = ψ₀ + ½ω ŝ,   ŝ = 2s/L.

  Constant curvature (σ = 0, ω = 0) is a circular arc (kidney), curvature
  growing linearly along the axis is a clothoid (sickle), and a rotating
  curvature vector is a helix (spiral): the Frenet torsion is ``ψ' = ω/L``.
  The total turning is ``∫κ = β + σ``.

Theorem (embedding).  Let ``r(s)`` be the largest distance of the section at
``s`` from the axis.  If ``κ r < 1`` everywhere, and every pair ``s < t``
either has ``|γ(s) − γ(t)| > r(s) + r(t)`` or ``∫_s^t κ ≤ π/2`` with
``min(r(s), r(t)) · max_{[s,t]} κ < 1``, then ``X_θ`` is a C² embedding of S².
In particular (no Gaussian sphere) ``β + σ ≤ π/2`` and ``(β + 2σ) W / (2L) < 1``
suffice.  Proof in docs/MATH.md §1; :func:`certify` checks the pairwise
condition on 256 cells of the axis.

A cultivar is a probability law on Θ (:func:`sample`): Gaussian jitter in
natural coordinates around a mean shape, followed by the retraction
:func:`project` onto the admissible set.  :func:`descriptors` reads a shape
back from any surface, and :func:`classify` names it with the CIP tuber shape
descriptors (Gómez 2006).

Potatoes come out on their own from the mixture of the class laws
(:func:`sample_mixture`); its class weights can be tempered, π_c^{1/T}, from
the mixture itself (T = 1) to every class equally often (T = ∞)
(:func:`tempered`).  :func:`interpolate` is the segment between two shapes in
natural coordinates: the path the page morphs along from one draw to the next.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, fields, replace

import numpy as np

from .shape import unit_superellipsoid_radius

__all__ = ["Shape", "SHAPES", "SHAPE_NAMES", "GENERAL", "UNUSUAL", "CANONICAL", "MIXTURE", "Axis", "Embedding",
           "Certificate", "profile", "outline", "axis", "embed", "certify", "certify_shape", "sample",
           "sample_mixture", "tempered", "interpolate", "project", "descriptors", "classify"]


@dataclass(frozen=True)
class Shape:
    """θ ∈ Θ: the parameters of the shape formula (lengths in mm, angles in radians)."""

    length: float = 90.0          # L: arc length of the axis
    width_ratio: float = 0.66     # W / L
    flatness: float = 0.85        # T / W ≤ 1
    bluntness: float = 2.3        # p ≥ 2: exponent of the ends
    egg: float = 0.0              # ε, coefficient of P₁: > 0 broader at the apex (obovoid), < 0 ovoid
    spindle: float = 0.0          # ζ, coefficient of P₂: < 0 pointed ends, > 0 square shoulders
    club: float = 0.0             # χ, coefficient of P₃: χ < 0 with ε > 0, a slender handle and a broad head
    necks: int = 0                # k: number of constrictions
    neck_depth: float = 0.0       # δ ∈ [0, 1)
    bend: float = 0.0             # β: uniform part of the total turning of the axis
    sickle: float = 0.0           # σ: turning that ramps up toward the apex (clothoid)
    coil: float = 0.0             # ω: rotation of the bending plane along the axis (torsion × L)
    twist: float = 0.0            # rotation of the section along the axis
    plane: float = 0.0            # ψ₀: azimuth of the bending plane (0: in the width plane)
    knobbiness: float = 0.0       # secondary growth: probability scale of a knob at an eye
    fingers: int = 0              # secondary growth: digitate outgrowths

    @classmethod
    def from_params(cls, p) -> "Shape":
        return cls(**{f.name: getattr(p, f.name) for f in fields(cls)})

    def to_dict(self) -> dict:
        return asdict(self)

    def replace(self, **kw) -> "Shape":
        return replace(self, **kw)


MACRO_FIELDS = tuple(f.name for f in fields(Shape))

# ---------------------------------------------------------------------------
# the CIP tuber shapes as points of Θ
# ---------------------------------------------------------------------------

GENERAL = ("compressed", "round", "ovoid", "obovoid", "elliptic", "oblong", "long_oblong", "elongated")
UNUSUAL = ("flattened", "clavate", "reniform", "fusiform", "falcate", "spiral", "digitate", "concertina",
           "tuberosed")

SHAPE_NAMES = {   # CIP descriptor (Gómez 2006) → (English, Korean)
    "compressed": ("compressed", "눌린형"), "round": ("round", "둥근형"), "ovoid": ("ovoid", "달걀형"),
    "obovoid": ("obovoid", "거꿀달걀형"), "elliptic": ("elliptic", "타원형"), "oblong": ("oblong", "장타원형"),
    "long_oblong": ("long-oblong", "긴 장타원형"), "elongated": ("elongated", "길쭉형"),
    "flattened": ("flattened", "납작형"), "clavate": ("clavate", "곤봉형"), "reniform": ("reniform", "콩팥형"),
    "fusiform": ("fusiform", "방추형"), "falcate": ("falcate", "낫형"), "spiral": ("spiral", "나선형"),
    "digitate": ("digitate", "손가락형"), "concertina": ("concertina", "아코디언형"),
    "tuberosed": ("tuberosed", "혹형"),
}

SHAPES: dict[str, Shape] = {
    "compressed": Shape(length=60, width_ratio=1.14, flatness=0.80, bluntness=2.15),
    "round": Shape(length=72, width_ratio=0.95, flatness=0.88, bluntness=2.1),
    "ovoid": Shape(length=84, width_ratio=0.74, flatness=0.86, bluntness=2.1, egg=-0.26, bend=0.04),
    "obovoid": Shape(length=84, width_ratio=0.74, flatness=0.86, bluntness=2.1, egg=0.26, bend=0.04),
    "elliptic": Shape(length=88, width_ratio=0.70, flatness=0.84, bluntness=2.1, egg=0.03, bend=0.05),
    "oblong": Shape(length=100, width_ratio=0.56, flatness=0.84, bluntness=2.9, spindle=0.06, egg=0.03,
                    bend=0.06),
    "long_oblong": Shape(length=116, width_ratio=0.44, flatness=0.86, bluntness=3.0, spindle=0.05, egg=0.03,
                         bend=0.08),
    "elongated": Shape(length=126, width_ratio=0.30, flatness=0.88, bluntness=2.6, egg=0.04, bend=0.12),
    "flattened": Shape(length=80, width_ratio=0.86, flatness=0.46, bluntness=2.3, egg=0.04),
    "clavate": Shape(length=108, width_ratio=0.50, flatness=0.90, bluntness=2.3, egg=0.55, club=-0.30,
                     bend=0.10),
    "reniform": Shape(length=100, width_ratio=0.50, flatness=0.82, bluntness=2.6, egg=0.04, bend=1.50),
    "fusiform": Shape(length=116, width_ratio=0.40, flatness=0.90, bluntness=2.0, spindle=-0.55, bend=0.10),
    "falcate": Shape(length=122, width_ratio=0.30, flatness=0.90, bluntness=2.2, egg=0.06, bend=0.25,
                     sickle=0.90),
    "spiral": Shape(length=130, width_ratio=0.26, flatness=0.80, bluntness=2.3, bend=4.4, coil=2.6,
                    twist=1.2),
    "digitate": Shape(length=96, width_ratio=0.62, flatness=0.84, bluntness=2.3, egg=0.05, bend=0.06,
                      fingers=4),
    "concertina": Shape(length=120, width_ratio=0.42, flatness=0.90, bluntness=3.0, necks=2, neck_depth=0.30,
                        bend=0.08),
    "tuberosed": Shape(length=90, width_ratio=0.70, flatness=0.86, bluntness=2.2, egg=0.04, bend=0.06,
                       knobbiness=1.0),
}

# the potato we think of: θ₀, the point every deformation in the atlas starts from
CANONICAL = Shape(length=90.0, width_ratio=0.68, flatness=0.85, bluntness=2.3, egg=0.05, bend=0.08, twist=0.10)

# weights of the classes in a mixed basket – illustrative, not measured frequencies
MIXTURE = {"compressed": 4, "round": 12, "ovoid": 10, "obovoid": 10, "elliptic": 18, "oblong": 12,
           "long_oblong": 8, "elongated": 5, "flattened": 3, "clavate": 2, "reniform": 4, "fusiform": 2,
           "falcate": 3, "spiral": 1, "digitate": 2, "concertina": 2, "tuberosed": 2}

# ---------------------------------------------------------------------------
# profile and axis
# ---------------------------------------------------------------------------

_GRID = np.linspace(-1.0, 1.0, 4001)


def legendre(x):
    """P₁, P₂, P₃ on [−1, 1]."""
    x = np.asarray(x, dtype=float)
    return x, 0.5 * (3 * x * x - 1), 0.5 * (5 * x ** 3 - 3 * x)


def profile(x, sh: Shape) -> np.ndarray:
    """m(x) = exp(ε P₁ + ζ P₂ + χ P₃) (1 − δ cos²((k + 1)π(1 + x)/2)), not normalised."""
    P1, P2, P3 = legendre(x)
    m = np.exp(sh.egg * P1 + sh.spindle * P2 + sh.club * P3)
    if sh.necks > 0 and sh.neck_depth > 0:
        m = m * (1.0 - sh.neck_depth * np.cos(0.5 * np.pi * (sh.necks + 1) * (1.0 + P1)) ** 2)
    return m


def section_radius(x, p: float) -> np.ndarray:
    """ρ_p(x) = (1 − |x|^p)^{1/2}: radius of the section of K_p at x."""
    return np.sqrt(np.clip(1.0 - np.abs(np.asarray(x, dtype=float)) ** p, 0.0, None))


def _profile_norm(sh: Shape) -> float:
    return float((profile(_GRID, sh) * section_radius(_GRID, max(2.0, sh.bluntness))).max())


def outline(x, sh: Shape) -> np.ndarray:
    """Half-width of the straight body divided by W/2: m̂(x) ρ_p(x), with maximum 1."""
    return profile(x, sh) * section_radius(x, max(2.0, sh.bluntness)) / _profile_norm(sh)


def axis_curvature(s_hat, sh: Shape):
    """Bishop curvatures (k₁, k₂) in 1/mm at ŝ = 2s/L."""
    s_hat = np.asarray(s_hat, dtype=float)
    kap = (sh.bend + sh.sickle * (1.0 + s_hat)) / sh.length
    psi = sh.plane + 0.5 * sh.coil * s_hat
    return kap * np.cos(psi), kap * np.sin(psi)


@dataclass
class Axis:
    """The axis γ with its Bishop frame, sampled at arc lengths ``s`` (0 = middle of the tuber)."""

    s: np.ndarray
    P: np.ndarray
    T: np.ndarray
    N1: np.ndarray
    N2: np.ndarray
    k1: np.ndarray
    k2: np.ndarray

    @property
    def kappa(self) -> np.ndarray:
        return np.hypot(self.k1, self.k2)

    @property
    def total_curvature(self) -> float:
        k, s = self.kappa, self.s
        return float(np.sum(0.5 * (k[1:] + k[:-1]) * np.diff(s)))

    def frame(self, s):
        """Position and orthonormal Bishop frame at arbitrary arc lengths (interpolated, re-orthonormalised)."""
        s = np.asarray(s, dtype=float)

        def lerp(A):
            return np.stack([np.interp(s, self.s, A[:, c]) for c in range(3)], -1)

        P, T, N1 = lerp(self.P), lerp(self.T), lerp(self.N1)
        T /= np.linalg.norm(T, axis=-1, keepdims=True)
        N1 = N1 - np.sum(N1 * T, -1, keepdims=True) * T
        N1 /= np.linalg.norm(N1, axis=-1, keepdims=True)
        return P, T, N1, np.cross(T, N1)


def _se3_steps(w: np.ndarray, h: np.ndarray):
    """Exact flows of the frame equation over steps ``h`` with constant body curvature ``w`` (n, 3).

    With Ω = h[w]× and θ = |h w|: the rotation is exp Ω = I + (sin θ/θ)Ω + ((1 − cos θ)/θ²)Ω²
    (Rodrigues) and the axis advances by h·(I + ((1 − cos θ)/θ²)Ω + ((θ − sin θ)/θ³)Ω²)e₁ – the
    exponential map of SE(3); each step is a helical arc.
    """
    n = len(w)
    O = np.zeros((n, 3, 3))
    O[:, 0, 1], O[:, 0, 2] = -w[:, 2], w[:, 1]
    O[:, 1, 0], O[:, 1, 2] = w[:, 2], -w[:, 0]
    O[:, 2, 0], O[:, 2, 1] = -w[:, 1], w[:, 0]
    O *= h[:, None, None]
    th = np.abs(h) * np.linalg.norm(w, axis=1)
    small = th < 1e-6
    ths = np.where(small, 1.0, th)
    A = np.where(small, 1.0 - th ** 2 / 6, np.sin(ths) / ths)
    B = np.where(small, 0.5 - th ** 2 / 24, (1 - np.cos(ths)) / ths ** 2)
    C = np.where(small, 1.0 / 6 - th ** 2 / 120, (ths - np.sin(ths)) / ths ** 3)
    O2 = O @ O
    eye = np.eye(3)[None]
    E = eye + A[:, None, None] * O + B[:, None, None] * O2
    V = eye + B[:, None, None] * O + C[:, None, None] * O2
    return E, h[:, None] * V[:, :, 0]


def axis(sh: Shape, n: int = 1025) -> Axis:
    """Integrate the natural equation from the middle of the axis (frame = identity there) to both ends.

    Midpoint curvature on each step and the exact SE(3) flow per step: a
    second-order Lie group integrator that keeps the frame orthonormal.
    """
    L = float(sh.length)
    s_hat = np.linspace(-1.0, 1.0, n)
    s = 0.5 * L * s_hat
    k1, k2 = axis_curvature(s_hat, sh)
    mid = 0.5 * (s_hat[1:] + s_hat[:-1])
    m1, m2 = axis_curvature(mid, sh)
    w = np.stack([np.zeros_like(m1), -m2, m1], 1)      # body angular velocity: Ω = −k₂N₁ + k₁N₂
    ds = np.diff(s)
    Ef, Vf = _se3_steps(w, ds)                         # step i → i+1
    Eb, Vb = _se3_steps(w, -ds)                        # step i+1 → i
    R = np.zeros((n, 3, 3))
    P = np.zeros((n, 3))
    c = n // 2
    R[c] = np.eye(3)
    for i in range(c, n - 1):
        P[i + 1] = P[i] + R[i] @ Vf[i]
        R[i + 1] = R[i] @ Ef[i]
    for i in range(c, 0, -1):
        P[i - 1] = P[i] + R[i] @ Vb[i - 1]
        R[i - 1] = R[i] @ Eb[i - 1]
    return Axis(s=s, P=P, T=R[:, :, 0], N1=R[:, :, 1], N2=R[:, :, 2], k1=k1, k2=k2)


# ---------------------------------------------------------------------------
# the embedding and its certificate
# ---------------------------------------------------------------------------

@dataclass
class Certificate:
    max_kr: float               # max κ r over the axis: < 1 ⇒ the tube map is an immersion
    total_curvature: float      # ∫ κ ds
    corollary: bool             # ∫κ ≤ π/2 and κ_max r_max < 1 (closed-form sufficient condition)
    certified: bool             # the pairwise condition of the theorem holds on all pairs of cells
    min_clearance: float        # mm: smallest |γ(s) − γ(t)| − r(s) − r(t) over pairs that need the ball test

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Embedding:
    X: np.ndarray               # (n, 3) points of the surface
    x: np.ndarray               # (n,) axial coordinate ∈ [−1, 1] (heel −1, apex +1)
    rho: np.ndarray             # (n,) distance from the axis
    axis: Axis
    shape: Shape
    certificate: Certificate


def certify(ax: Axis, x: np.ndarray, rho: np.ndarray, cells: int = 256) -> Certificate:
    """Check the hypotheses of the embedding theorem on ``cells`` pieces of the axis.

    ``r`` on a cell is the largest ``rho`` of the points whose axial coordinate
    falls in it; κ on a cell is its maximum (κ is linear in ŝ, so it is
    attained at an end).  A disk of a cell lies in the ball of radius ``r + h``
    about the cell's midpoint (``h`` = half the cell length), so the ball test
    with inflated radii covers every pair of points of two cells.
    """
    n = len(ax.s)
    L = ax.s[-1] - ax.s[0]
    edges = np.linspace(-1.0, 1.0, cells + 1)
    j = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, cells - 1)
    r = np.zeros(cells)
    np.maximum.at(r, j, rho)
    for _ in range(2):                                        # cells that no sample point hit
        empty = r == 0
        if not empty.any():
            break
        r[empty] = np.maximum(np.roll(r, 1), np.roll(r, -1))[empty]
    kap = ax.kappa
    k_at = lambda xx: np.interp(xx, 2 * ax.s / L, kap)       # noqa: E731
    kc = np.maximum(k_at(edges[:-1]), k_at(edges[1:]))
    sc = 0.5 * L * edges
    Kc = 0.5 * (k_at(edges[:-1]) + k_at(edges[1:])) * np.diff(sc)
    Pc, _, _, _ = ax.frame(0.5 * (sc[1:] + sc[:-1]))
    h = 0.5 * L / cells
    max_kr = float((kc * r).max())
    Kcum = np.concatenate([[0.0], np.cumsum(Kc)])
    I, J = np.triu_indices(cells, 1)
    K_ij = Kcum[J + 1] - Kcum[I]
    kmax = np.empty((cells, cells))
    for i in range(cells):
        kmax[i, i:] = np.maximum.accumulate(kc[i:])
    local = (K_ij <= 0.5 * np.pi) & (np.minimum(r[I], r[J]) * kmax[I, J] < 1.0)
    gap = np.linalg.norm(Pc[I] - Pc[J], axis=1) - (r[I] + h) - (r[J] + h)
    ok = local | (gap > 0)
    total = float(Kcum[-1])
    corollary = total <= 0.5 * np.pi and float(kc.max() * r.max()) < 1.0
    need = ~local
    return Certificate(max_kr=max_kr, total_curvature=total, corollary=bool(corollary),
                       certified=bool(max_kr < 1.0 and ok.all()),
                       min_clearance=float(gap[need].min()) if need.any() else math.inf)


def certify_shape(sh: Shape, margin: float = 1.0, n_axis: int = 513) -> Certificate:
    """Certificate of the formula itself (no Gaussian sphere): r = ½W m̂ ρ_p, times ``margin``."""
    x = np.linspace(-1.0, 1.0, 2049)
    rho = 0.5 * sh.width_ratio * sh.length * outline(x, sh) * margin
    return certify(axis(sh, n_axis), x, rho)


def embed(U: np.ndarray, sh: Shape, radial: np.ndarray | None = None, n_axis: int = 1025) -> Embedding:
    """X_θ(u) for the unit vectors ``U``; ``radial`` multiplies the radial map (a Gaussian random sphere)."""
    t = unit_superellipsoid_radius(U, max(2.0, sh.bluntness))
    if radial is not None:
        t = t * radial
    xi = U * t[:, None]
    lo, hi = float(xi[:, 0].min()), float(xi[:, 0].max())
    c = 2.0 / (hi - lo)
    x = np.clip(c * (xi[:, 0] - 0.5 * (lo + hi)), -1.0, 1.0)
    L = float(sh.length)
    W = sh.width_ratio * L
    T = min(1.0, sh.flatness) * W
    mh = profile(x, sh) / _profile_norm(sh)
    Y, Z = 0.5 * W * mh * c * xi[:, 1], 0.5 * T * mh * c * xi[:, 2]
    tau = 0.5 * sh.twist * x
    ct, st = np.cos(tau), np.sin(tau)
    Y, Z = ct * Y - st * Z, st * Y + ct * Z
    ax = axis(sh, n_axis)
    P, _, N1, N2 = ax.frame(0.5 * L * x)
    X = P + Y[:, None] * N1 + Z[:, None] * N2
    rho = np.hypot(Y, Z)
    return Embedding(X=X, x=x, rho=rho, axis=ax, shape=sh, certificate=certify(ax, x, rho))


def embed_certified(U: np.ndarray, sh: Shape, radial: np.ndarray | None = None, n_axis: int = 1025) -> Embedding:
    """:func:`embed`, with the axis straightened just enough that this very surface is certified.

    The margin that :func:`project` keeps for the random sphere covers it only
    with high probability.  Here the hypotheses are tested on the embedded
    points with this ``radial`` itself.  A straight axis (κ = 0) always passes
    (every pair is local and κr = 0), so bisection on λ ∈ [0, 1] for (λβ, λσ)
    ends on a certified surface: every potato the pipeline emits is embedded.
    """
    e = embed(U, sh, radial, n_axis)
    if e.certificate.certified or (sh.bend == 0 and sh.sickle == 0):
        return e
    lo, hi, best = 0.0, 1.0, embed(U, sh.replace(bend=0.0, sickle=0.0), radial, n_axis)
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        trial = embed(U, sh.replace(bend=mid * sh.bend, sickle=mid * sh.sickle), radial, n_axis)
        if trial.certificate.certified:
            lo, best = mid, trial
        else:
            hi = mid
    return best


# ---------------------------------------------------------------------------
# the probability law of a cultivar
# ---------------------------------------------------------------------------

def _clamp(sh: Shape) -> Shape:
    return sh.replace(
        length=max(5.0, sh.length), width_ratio=float(np.clip(sh.width_ratio, 0.05, 2.0)),
        flatness=float(np.clip(sh.flatness, 0.2, 1.0)), bluntness=max(2.0, sh.bluntness),
        necks=max(0, int(sh.necks)), neck_depth=float(np.clip(sh.neck_depth, 0.0, 0.9)),
        bend=abs(sh.bend), sickle=abs(sh.sickle), fingers=max(0, int(sh.fingers)),
        knobbiness=max(0.0, sh.knobbiness),
    )


def project(sh: Shape, margin: float = 1.0) -> Shape:
    """Retraction onto Θ: clamp the box constraints, then straighten the axis just enough.

    The straight shape (β = σ = 0) is always admissible; the largest
    λ ∈ [0, 1] for which (λβ, λσ) passes :func:`certify_shape` is found by bisection.
    """
    sh = _clamp(sh)
    if sh.bend == 0 and sh.sickle == 0:
        return sh
    if certify_shape(sh, margin).certified:
        return sh
    lo, hi = 0.0, 1.0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if certify_shape(sh.replace(bend=mid * sh.bend, sickle=mid * sh.sickle), margin).certified:
            lo = mid
        else:
            hi = mid
    return sh.replace(bend=lo * sh.bend, sickle=lo * sh.sickle)


def sample(mean: Shape, rng: np.random.Generator, spread: float = 1.0, margin: float = 1.0) -> Shape:
    """One individual of a cultivar whose mean shape is ``mean``.

    Gaussian jitter in natural coordinates (log-normal for lengths and ratios,
    additive for the Legendre coefficients), a uniformly random side for the
    bending plane and a random handedness for twist and coil, then the
    retraction onto Θ.  ``spread = 0`` returns the mean itself.
    """
    if spread <= 0:
        return project(mean, margin)
    v = float(spread)
    g = rng.standard_normal(14)
    side = 0.0 if rng.random() < 0.5 else np.pi
    hand = 1.0 if rng.random() < 0.5 else -1.0
    sh = mean.replace(
        length=mean.length * math.exp(0.10 * v * g[0]),
        width_ratio=mean.width_ratio * math.exp(0.06 * v * g[1]),
        flatness=min(1.0, mean.flatness * math.exp(0.06 * v * g[2])),
        bluntness=2.0 + (mean.bluntness - 2.0) * math.exp(0.25 * v * g[3]),
        egg=mean.egg + 0.06 * v * g[4],
        spindle=mean.spindle + 0.05 * v * g[5],
        club=mean.club + 0.03 * v * g[6],
        neck_depth=mean.neck_depth * math.exp(0.15 * v * g[7]),
        bend=abs(mean.bend * (1 + 0.2 * v * g[8]) + 0.04 * v * g[9]),
        sickle=mean.sickle * math.exp(0.3 * v * g[10]),
        coil=hand * mean.coil * (1 + 0.15 * v * g[11]),
        twist=hand * mean.twist * (1 + 0.5 * v * g[12]),
        plane=mean.plane + side + 0.15 * v * g[13],
    )
    return project(sh, margin)


def tempered(weights: dict | None = None, temperature: float = 1.0) -> dict:
    """Class weights π_c^{1/T} / Σ_c π_c^{1/T}.

    T = 1 is the mixture itself, T → ∞ draws every class equally often, and
    in between the entropy of the class grows with T (a power of a
    distribution flattens it).  Classes with weight 0 stay out at every T.
    """
    weights = MIXTURE if weights is None else weights
    if temperature <= 0:
        raise ValueError("temperature must be positive")
    keys = [k for k, v in weights.items() if v > 0]
    w = np.array([1.0 if math.isinf(temperature) else float(weights[k]) ** (1.0 / temperature) for k in keys])
    return dict(zip(keys, (w / w.sum()).tolist()))


def sample_mixture(rng: np.random.Generator, spread: float = 1.0, margin: float = 1.0,
                   weights: dict | None = None, temperature: float = 1.0) -> tuple[str, Shape]:
    """θ from the mixture Σ_c π_c · law(SHAPES[c]): first a class c with probability π_c, then an individual.

    ``temperature`` tempers the class weights (:func:`tempered`); ``math.inf``
    draws the classes uniformly – the most varied stream of potatoes.
    """
    pi = tempered(weights, temperature)
    keys = list(pi)
    c = keys[int(rng.choice(len(keys), p=np.array([pi[k] for k in keys])))]
    return c, sample(SHAPES[c], rng, spread, margin)


def interpolate(a: Shape, b: Shape, t: float) -> Shape:
    """The point ``t ∈ [0, 1]`` of the segment from ``a`` to ``b`` in natural coordinates.

    Lengths and ratios move log-linearly (the coordinates the law is Gaussian
    in), ``p``, the Legendre coefficients and the angles linearly, and the
    azimuth ψ₀ along the shorter arc.  The number of constrictions is an
    integer: their depth falls to 0 on the first half of the path and rises
    on the second, and k switches at t = ½ where δ = 0 and the profile does
    not depend on k, so the surface moves continuously.  Secondary growth
    (knobs, fingers) is taken from the nearer end.  The result is not
    projected: compose with :func:`project` (or certify the surface itself).
    """
    t = float(min(1.0, max(0.0, t)))
    lin = lambda u, v: (1.0 - t) * u + t * v              # noqa: E731
    geo = lambda u, v: u ** (1.0 - t) * v ** t             # noqa: E731
    if a.necks == b.necks:
        necks, depth = a.necks, lin(a.neck_depth, b.neck_depth)
    elif t < 0.5:
        necks, depth = a.necks, a.neck_depth * (1.0 - 2.0 * t)
    else:
        necks, depth = b.necks, b.neck_depth * (2.0 * t - 1.0)
    near = a if t < 0.5 else b
    return Shape(
        length=geo(a.length, b.length), width_ratio=geo(a.width_ratio, b.width_ratio),
        flatness=min(1.0, geo(a.flatness, b.flatness)), bluntness=lin(a.bluntness, b.bluntness),
        egg=lin(a.egg, b.egg), spindle=lin(a.spindle, b.spindle), club=lin(a.club, b.club),
        necks=necks, neck_depth=depth, bend=lin(a.bend, b.bend), sickle=lin(a.sickle, b.sickle),
        coil=lin(a.coil, b.coil), twist=lin(a.twist, b.twist),
        plane=a.plane + t * math.remainder(b.plane - a.plane, 2.0 * math.pi),
        knobbiness=near.knobbiness, fingers=near.fingers,
    )


# ---------------------------------------------------------------------------
# reading a shape back: descriptors and the CIP classes
# ---------------------------------------------------------------------------

def descriptors(X: np.ndarray, x: np.ndarray, rings: int = 40) -> dict:
    """Shape descriptors of a surface from its sections of constant axial coordinate ``x``.

    Uses only the points: centroids of the rings give the axis, the extent of
    each ring in its own plane gives width and thickness.
    """
    X = np.asarray(X, dtype=float)
    edges = np.linspace(-1.0, 1.0, rings + 1)
    xc = 0.5 * (edges[1:] + edges[:-1])
    b = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, rings - 1)
    order = np.argsort(b, kind="stable")
    splits = np.split(order, np.cumsum(np.bincount(b, minlength=rings))[:-1])
    good = np.array([len(sp) >= 8 for sp in splits])
    C = np.array([X[sp].mean(0) if len(sp) else np.zeros(3) for sp in splits])
    xg, Cg = xc[good], C[good]
    Tg = np.gradient(Cg, xg, axis=0)
    Tg /= np.linalg.norm(Tg, axis=1, keepdims=True)
    w = np.zeros(len(xg))
    t = np.zeros(len(xg))
    for k, sp in enumerate(np.array(splits, dtype=object)[good]):
        Q = X[sp] - Cg[k]
        Q = Q - np.outer(Q @ Tg[k], Tg[k])
        ev, evec = np.linalg.eigh(Q.T @ Q)
        e1 = evec[:, 2]
        e2 = np.cross(Tg[k], e1)
        w[k], t[k] = np.abs(Q @ e1).max(), np.abs(Q @ e2).max()
    stations = np.linspace(-0.8, 0.8, 9)
    S = np.stack([np.interp(stations, xg, Cg[:, c]) for c in range(3)], 1)
    ch = np.diff(S, axis=0)
    seg = np.linalg.norm(ch, axis=1)
    ch /= seg[:, None]
    # axis length: the polyline of the stations, extended to the heel and the apex along its end chords.
    # (Through all 40 ring centroids the polyline would add their lateral noise to the length – the
    # length of a noisy curve is biased upwards – and the extreme points sit off the axis.)
    heel, apex = X[int(np.argmin(x))], X[int(np.argmax(x))]
    L_axis = float(seg.sum() + max(0.0, (S[0] - heel) @ ch[0]) + max(0.0, (apex - S[-1]) @ ch[-1]))
    W, T = 2 * w.max(), 2 * t.max()
    ws = np.convolve(np.pad(w, 1, mode="edge"), np.ones(3) / 3, mode="valid") / w.max()
    at = lambda q: float(np.interp(q, xg, ws))  # noqa: E731
    hc = np.diff(S[[0, len(S) // 2, -1]], axis=0)
    hc /= np.linalg.norm(hc, axis=1, keepdims=True)
    turn = np.arccos(np.clip(np.sum(ch[1:] * ch[:-1], 1), -1, 1))
    sv = np.linalg.svd(S - S.mean(0), compute_uv=False)
    inner = (xg > -0.85) & (xg < 0.85)
    wi = ws[inner]
    necks = 0
    for k in range(1, len(wi) - 1):
        if wi[k] <= wi[k - 1] and wi[k] < wi[k + 1]:
            depth = 1.0 - wi[k] / min(wi[:k].max(), wi[k + 1:].max())
            necks += int(depth > 0.08)
    half = len(turn) // 2
    k_heel, k_apex = float(turn[:half].sum()), float(turn[half + 1:].sum())
    return dict(
        axis_length_mm=L_axis, width_mm=float(W), thickness_mm=float(T),
        aspect=L_axis / W, flatness=float(T / W),
        egg=float(np.mean(ws[(xg > 0.25) & (xg < 0.75)]) - np.mean(ws[(xg > -0.75) & (xg < -0.25)])),
        head=at(0.6) / at(-0.6), tips=0.5 * (at(-0.8) + at(0.8)), necks=necks,
        # net bend: the turning between the half-chords A→B, B→C (x = −0.8, 0, 0.8) is half the arc AC on a
        # circle wherever B lies on it (inscribed angle theorem), so / 0.4 estimates the whole axis's turning
        # β + σ; a point-symmetric S-wobble gives B − A = C − B and cancels
        bend=float(np.arccos(np.clip(hc[0] @ hc[1], -1, 1))) / 0.4,
        turning=float(turn.sum()) / 0.7,                                 # total: Σ |turning angles| (noisy)
        sickle=(k_apex - k_heel) / max(k_apex + k_heel, 1e-9),
        nonplanarity=float(sv[2] / sv[0]),
    )


def classify(d: dict, knobs: int = 0, fingers: int = 0) -> str:
    """Name a shape with the CIP descriptors from :func:`descriptors` (and the secondary growth counts)."""
    if fingers >= 2:
        return "digitate"
    if knobs >= 5:
        return "tuberosed"
    if d["nonplanarity"] > 0.065 and d["bend"] > 0.75:
        return "spiral"
    if d["necks"] >= 1:
        return "concertina"
    if d["bend"] > 0.75:
        return "falcate" if d["aspect"] >= 2.4 else "reniform"
    if d["aspect"] >= 1.5 and (d["head"] > 1.6 or d["head"] < 1 / 1.6):
        return "clavate"
    if d["aspect"] >= 1.9 and d["tips"] < 0.47:
        return "fusiform"
    if d["flatness"] < 0.6 and d["aspect"] < 1.6:
        return "flattened"
    a = d["aspect"]
    if a < 0.97:
        return "compressed"
    if a < 1.16:
        return "round"
    if a < 1.6:
        if d["egg"] > 0.08:
            return "obovoid"
        if d["egg"] < -0.08:
            return "ovoid"
        return "elliptic"
    if a < 2.0:
        return "oblong" if d["tips"] >= 0.6 else "elliptic"
    if a < 2.8:
        return "long_oblong"
    return "elongated"
