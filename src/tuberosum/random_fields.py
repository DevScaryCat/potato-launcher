"""Gaussian random fields on the sphere and on curved surfaces.

Two complementary constructions are used:

* **Gaussian random sphere** (Muinonen et al. 1996) – the model planetary
  scientists use for "potato-shaped" asteroids and dust grains.  The log-radius
  is an isotropic Gaussian field expanded in real spherical harmonics with an
  angular power spectrum ``c_l ∝ l^-ν``.

* **SPDE Matérn fields on a manifold** (Lindgren, Rue & Lindström 2011).  A
  Matérn field ``x`` on a 2-manifold is the stationary solution of

      (κ² − Δ)^{α/2} x = W,      ν = α − 1,   range ρ ≈ √(8ν) / κ,

  with ``W`` white noise.  A linear finite-element discretisation turns this
  into sparse solves with ``K = κ² M + L``:  ``x = K⁻¹ M^{½} z`` for α = 2 and
  ``x = (K⁻¹ M)^{α/2 − 1} K⁻¹ M^{½} z`` for even α.  Because the operator lives
  on the *actual* potato surface, bumps are isotropic in the surface metric –
  no stretching from the sphere parameterisation.  ``κ`` may vary per vertex
  (non-stationary fields).
"""

from __future__ import annotations

from math import factorial, pi, sqrt

import numpy as np
import scipy.sparse as sp

from .dec import MeshOperators, SPDSolver

__all__ = ["real_sph_harm", "isotropic_field", "gaussian_random_sphere", "great_circle", "matern_field",
           "MaternSampler"]


def real_sph_harm(lmax: int, U: np.ndarray) -> np.ndarray:
    """Orthonormal real spherical harmonics up to degree ``lmax``.

    Columns are ordered ``l = 0..lmax`` and ``m = -l..l`` (index ``l² + l + m``).
    Uses the standard three-term recurrence for associated Legendre functions.
    """
    U = np.asarray(U, dtype=float)
    ct = np.clip(U[:, 2], -1.0, 1.0)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    phi = np.arctan2(U[:, 1], U[:, 0])
    n = len(U)
    P: dict[tuple[int, int], np.ndarray] = {(0, 0): np.ones(n)}
    for m in range(lmax + 1):
        if m > 0:
            P[(m, m)] = P[(m - 1, m - 1)] * (2 * m - 1) * st
        if m + 1 <= lmax:
            P[(m + 1, m)] = (2 * m + 1) * ct * P[(m, m)]
        for l in range(m + 2, lmax + 1):
            P[(l, m)] = ((2 * l - 1) * ct * P[(l - 1, m)] - (l + m - 1) * P[(l - 2, m)]) / (l - m)
    Y = np.empty((n, (lmax + 1) ** 2))
    for l in range(lmax + 1):
        for m in range(-l, l + 1):
            am = abs(m)
            N = sqrt((2 * l + 1) / (4 * pi) * factorial(l - am) / factorial(l + am))
            if m == 0:
                y = N * P[(l, 0)]
            elif m > 0:
                y = sqrt(2.0) * N * P[(l, m)] * np.cos(m * phi)
            else:
                y = sqrt(2.0) * N * P[(l, am)] * np.sin(am * phi)
            Y[:, l * l + l + m] = y
    return Y


def isotropic_field(
    U: np.ndarray,
    rng: np.random.Generator,
    lmin: int = 2,
    lmax: int = 7,
    spectral_index: float = 3.5,
) -> np.ndarray:
    """Unit-variance isotropic Gaussian field ``s`` on S² with Legendre spectrum ``c_l ∝ l^-spectral_index``.

    ``l = lmin..lmax``.  By the addition theorem, Var a_lm = 4π c_l / (2l+1)
    gives Var s = Σ c_l = 1.
    """
    ls = np.arange(lmin, lmax + 1)
    c = ls.astype(float) ** (-spectral_index)
    c /= c.sum()
    Y = real_sph_harm(lmax, U)
    s = np.zeros(len(U))
    for l, cl in zip(ls, c):
        a = rng.normal(0.0, sqrt(4 * pi * cl / (2 * l + 1)), 2 * l + 1)
        s += Y[:, l * l:(l + 1) * (l + 1)] @ a
    return s


def gaussian_random_sphere(
    U: np.ndarray,
    rng: np.random.Generator,
    sigma: float,
    lmin: int = 2,
    lmax: int = 7,
    spectral_index: float = 3.5,
) -> np.ndarray:
    """Radial factor ``r(u) = exp(σ s(u) − σ²/2)`` of a Gaussian random sphere.

    ``s`` is the unit-variance isotropic field of :func:`isotropic_field`.  The
    lognormal form keeps the radius positive and makes E[r] = 1.
    """
    return np.exp(sigma * isotropic_field(U, rng, lmin, lmax, spectral_index) - 0.5 * sigma * sigma)


def great_circle(a: np.ndarray, b: np.ndarray, t: float) -> np.ndarray:
    """``cos(πt/2) a + sin(πt/2) b``: a path from ``a`` (t = 0) to ``b`` (t = 1) that never leaves the law.

    If ``a`` and ``b`` are independent centred Gaussian fields with the same
    covariance C, every point of the path is centred Gaussian with covariance
    cos² C + sin² C = C: the same law as ``a`` (a Gaussian measure is invariant
    under rotations of the pair).  A straight line would shrink the variance
    by (1 − t)² + t², to ½ in the middle.
    """
    phi = 0.5 * pi * float(t)
    return np.cos(phi) * np.asarray(a) + np.sin(phi) * np.asarray(b)


class MaternSampler:
    """Draw SPDE Matérn fields on a fixed mesh (factorisation is cached per κ)."""

    def __init__(self, ops: MeshOperators):
        self.ops = ops
        self._cache: dict = {}

    def _solver(self, kappa) -> SPDSolver:
        key = float(kappa) if np.isscalar(kappa) else id(kappa)
        if key not in self._cache:
            k2 = np.asarray(kappa, dtype=float) ** 2 * np.ones(self.ops.n)
            K = sp.diags(k2 * self.ops.mass) + self.ops.L
            self._cache[key] = SPDSolver(K)
        return self._cache[key]

    def sample(
        self,
        rng: np.random.Generator,
        length_scale: float | np.ndarray,
        nu: int = 1,
        normalize: bool = True,
    ) -> np.ndarray:
        """Matérn field with smoothness ``ν ∈ {1, 3, 5}`` and practical range ``length_scale``."""
        if nu not in (1, 3, 5):
            raise ValueError("integer-order SPDE: ν must be 1, 3 or 5 (α = ν + 1 even)")
        kappa = np.sqrt(8.0 * nu) / np.asarray(length_scale, dtype=float)
        solve = self._solver(kappa)
        m = self.ops.mass
        x = solve(np.sqrt(m) * rng.standard_normal(self.ops.n))
        for _ in range((nu + 1) // 2 - 1):
            x = solve(m * x)
        if normalize:
            w = m / m.sum()
            x = x - (w * x).sum()
            x = x / sqrt(max((w * x * x).sum(), 1e-300))
        return x


def matern_field(ops: MeshOperators, rng: np.random.Generator, length_scale, nu: int = 1) -> np.ndarray:
    return MaternSampler(ops).sample(rng, length_scale, nu)
