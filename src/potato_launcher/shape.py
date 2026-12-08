"""Small shape kernels: the superellipsoid radial map, bumps and the admissible normal offset.

Coordinates: x is the long (heel → apex) axis, y the width, z the thickness,
so a potato lies flat on the table with +z up.
"""

from __future__ import annotations

import numpy as np

__all__ = ["unit_superellipsoid_radius", "wendland_c2", "soft_bump", "admissible_offset"]


def unit_superellipsoid_radius(U: np.ndarray, n: float, iters: int = 40) -> np.ndarray:
    """Radius t(u) with |t uₓ|ⁿ + (t u_y)² + (t u_z)² = 1 (Newton, from the convex side).

    n = 2 is the unit sphere; n > 2 squares off the two ends of the tuber.
    """
    A = np.abs(U[:, 0]) ** n
    B = U[:, 1] ** 2 + U[:, 2] ** 2
    t = np.ones(len(U))
    for _ in range(iters):
        f = A * t ** n + B * t * t - 1.0
        df = n * A * t ** (n - 1) + 2.0 * B * t
        t = np.maximum(t - f / np.maximum(df, 1e-12), 1e-6)
    return t


def wendland_c2(r: np.ndarray) -> np.ndarray:
    """Wendland's compactly supported C² RBF ψ(r) = (1−r)⁴₊ (4r+1)."""
    r = np.clip(r, 0.0, 1.0)
    return (1.0 - r) ** 4 * (4.0 * r + 1.0)


def soft_bump(s: np.ndarray, power: int = 3) -> np.ndarray:
    """(1 − s²)ᵖ₊ : C^{p−1} bump with support |s| < 1."""
    return np.clip(1.0 - s * s, 0.0, None) ** power


def admissible_offset(h: np.ndarray, k_max: np.ndarray, k_min: np.ndarray, theta: float = 0.5) -> np.ndarray:
    """Saturate a normal offset so that ``X + h n`` stays an immersion.

    For ``X' = X + h n`` with outward ``n``, ``dX' = (I + h S) dX`` up to a
    normal term ``n ⊗ ∇h``, with ``S`` the shape operator (eigenvalues ``κ₁ ≥ κ₂``,
    convex ⇒ κ > 0).  The parallel surface is regular iff ``1 + h κᵢ > 0`` for
    both principal curvatures.  Otherwise it has crossed the focal surface and
    folds: inward offsets on a narrow tip, outward offsets in a crease.

    ``h`` is replaced by ``c tanh(h / c)``, with ``c = θ / κ₁`` inward and
    ``c = θ / (−κ₂)`` outward.  This map is the identity to second order at 0,
    so small offsets are untouched, and it guarantees ``1 + h κᵢ ≥ 1 − θ``.
    """
    h = np.asarray(h, dtype=float)
    k = np.where(h < 0, np.maximum(k_max, 0.0), np.maximum(-np.asarray(k_min), 0.0))
    c = theta / np.where(k > 0, k, 1.0)
    return np.where(k > 0, c * np.tanh(h / c), h)
