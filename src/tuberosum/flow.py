"""Large deformations as flows of smooth vector fields.

Normal displacement ``x ↦ x + δ(x) n(x)`` is only safe while ``|δ|`` stays
below the reach of the surface.  Large features – knobs from secondary growth,
the global asymmetry of a tuber – are instead produced by the time-1 flow
``φ = φ₁`` of a smooth velocity field ``v``::

    d/dt φ_t(x) = v(φ_t(x)),    φ₀ = id.

If ``v`` is C¹ with bounded derivative (here: finite sums of Gaussian or
compactly supported Wendland kernels) then ``φ_t`` is a C¹ diffeomorphism of ℝ³
(Picard–Lindelöf + the flow property).  The image of an embedded sphere is
therefore again an embedded sphere: no self-intersections, genus preserved.
Liouville's formula ``det Dφ_t(x) = exp ∫₀ᵗ (div v)(φ_s(x)) ds > 0`` shows the
map is orientation preserving, and the rate of volume change is
``d/dt |Ω_t| = ∫_{Ω_t} div v`` – so a field with positive divergence is
literally a *growth* field.  This is the same construction as Large Deformation
Diffeomorphic Metric Mapping (LDDMM; Beg, Miller, Trouvé & Younes 2005), used
here generatively with random fields drawn from a Gaussian RKHS.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = ["KernelField", "flow", "random_rkhs_field", "growth_source"]


@dataclass
class KernelField:
    """v(x) = Σ_k ψ(|x − c_k| / σ_k) · (β_k + α_k (x − c_k) / σ_k)."""

    centers: np.ndarray          # (K, 3)
    widths: np.ndarray           # (K,)
    push: np.ndarray             # (K, 3)  translational part β_k (mm per unit time)
    expand: np.ndarray           # (K,)    radial part α_k (mm per unit time)
    kernel: str = "gaussian"     # 'gaussian' or 'wendland' (compact support)

    def _psi(self, r):
        if self.kernel == "gaussian":
            return np.exp(-0.5 * r * r)
        r = np.clip(r, 0.0, 1.0)
        return (1.0 - r) ** 4 * (4.0 * r + 1.0)

    def __call__(self, X: np.ndarray, chunk: int = 16384) -> np.ndarray:
        out = np.empty_like(X)
        C = self.centers.astype(np.float32)
        inv_w = (1.0 / self.widths).astype(np.float32)
        push = self.push.astype(np.float32)
        ex = (self.expand / self.widths).astype(np.float32)
        has_ex = bool(np.any(self.expand != 0))
        for s in range(0, len(X), chunk):
            Xs = X[s:s + chunk].astype(np.float32)
            D = Xs[:, None, :] - C[None, :, :]
            r2 = np.einsum("nkc,nkc->nk", D, D) * (inv_w * inv_w)[None, :]
            if self.kernel == "gaussian":
                w = np.exp(-0.5 * r2)
            else:
                w = self._psi(np.sqrt(r2))
            o = w @ push
            if has_ex:
                o += np.einsum("nk,nkc->nc", w * ex[None, :], D)
            out[s:s + chunk] = o
        return out

    def divergence(self, X: np.ndarray, h: float = 1e-3) -> np.ndarray:
        """Central-difference divergence (used for diagnostics only)."""
        div = np.zeros(len(X))
        for c in range(3):
            e = np.zeros(3)
            e[c] = h
            div += (self(X + e)[:, c] - self(X - e)[:, c]) / (2 * h)
        return div

    def jacobian_norm(self, X: np.ndarray, h: float = 1e-2) -> float:
        """max_x ‖Dv(x)‖₂ over sample points (central differences)."""
        J = np.empty((len(X), 3, 3))
        for c in range(3):
            e = np.zeros(3)
            e[c] = h
            J[:, :, c] = (self(X + e) - self(X - e)) / (2 * h)
        return float(np.linalg.norm(J, ord=2, axis=(1, 2)).max())


def flow(X: np.ndarray, field: KernelField, t1: float = 1.0, steps: int | None = None) -> np.ndarray:
    """Time-``t1`` flow by classical RK4.

    The step is chosen so that h·max‖Dv‖ ≤ ¼ on the sampled points (each RK
    stage is then a small perturbation of the identity, hence injective).
    """
    if steps is None:
        probe = X[:: max(1, len(X) // 4000)]
        lip = field.jacobian_norm(probe) * 1.25 + 1e-12
        steps = int(np.clip(np.ceil(4.0 * t1 * lip), 2, 64))
    h = t1 / steps
    Y = X.copy()
    for _ in range(steps):
        k1 = field(Y)
        k2 = field(Y + 0.5 * h * k1)
        k3 = field(Y + 0.5 * h * k2)
        k4 = field(Y + h * k3)
        Y += (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return Y


def random_rkhs_field(
    rng: np.random.Generator,
    lo: np.ndarray,
    hi: np.ndarray,
    width: float,
    n_side: int = 5,
) -> KernelField:
    """A random element of the Gaussian RKHS: Gaussian kernels on a jittered grid with i.i.d. N(0, I) weights."""
    g = [np.linspace(lo[c], hi[c], n_side) for c in range(3)]
    C = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)
    C += rng.normal(0, 0.15 * (hi - lo) / n_side, C.shape)
    K = len(C)
    return KernelField(C, np.full(K, width), rng.standard_normal((K, 3)), np.zeros(K), "gaussian")


def growth_source(center: np.ndarray, normal: np.ndarray, radius: float, height: float) -> KernelField:
    """Local growth that raises a rounded knob of ~``height`` mm.

    An isotropic expansion about a point just below the surface plus a push
    along the outward normal, both cut off by Wendland's C² kernel ψ.  The
    divergence of the expansion part is (α/σ)(1−r)³(3 + 9r − 32r²): positive
    in the core r < 0.478 (in units of σ) and negative in the outer shell, as it
    must be – a compactly supported field has ∫ div v = 0 over ℝ³.  What grows
    is the tuber: the flux through its skin is positive, so its volume
    increases (Reynolds: d|Ω_t|/dt = ∫_{Ω_t} div v = ∮ v·n).  Outside the ball
    of radius σ = 1.6·``radius`` the field vanishes and the flow is the
    identity; points inside never leave it (uniqueness of trajectories).
    """
    c = center - 0.35 * radius * normal
    w = 1.6 * radius
    return KernelField(
        centers=c[None, :],
        widths=np.array([w]),
        push=(1.1 * height * normal)[None, :],
        expand=np.array([0.9 * height]),
        kernel="wendland",
    )
