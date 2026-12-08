"""Uniformisation in practice: a conformal map from the potato to the round sphere.

By the uniformisation theorem every Riemannian metric on the 2-sphere is
conformal to the round one: there is a diffeomorphism ``f : M → S²`` and a
function ``u`` (the *conformal factor*) with ``g_M = e^{2u} f*g_{S²}``.  ``f`` is
unique up to the Möbius group PSL(2, ℂ).

* **Conformalised mean curvature flow** (Kazhdan, Solomon & Ben-Chen 2012)
  computes ``f``: iterate ``(M_t + δ L₀) X_{t+1} = M_t X_t`` with the *initial*
  stiffness ``L₀`` frozen and the mass ``M_t`` updated, renormalising area and
  centroid after every step.  For genus-0 surfaces the iteration converges (in
  practice) to a round sphere, and the vertex correspondence is a discrete
  conformal map.
* **Möbius normalisation.**  The remaining 3-parameter freedom (boosts of the
  ball model of H³) is fixed by moving the area-weighted barycentre to the
  origin (Douady–Earle conformal barycentre) with the ball automorphisms
  ``T_a(x) = ((1−|a|²)(x−a) − |x−a|² a) / (1 − 2⟨a,x⟩ + |a|²|x|²)``.
* **Quality** is measured per triangle by the quasi-conformal dilatation
  ``K = σ₁/σ₂ ≥ 1`` of the affine map between corresponding triangles
  (K = 1 exactly conformal) and orientation (no flipped faces = injective).

The resulting longitude/colatitude become texture coordinates in which a
photograph of potato skin can be applied without anisotropic stretching.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .dec import MeshOperators
from .mesh import normalize

__all__ = ["conformal_sphere", "mobius_center", "quasiconformal_dilatation", "spherical_uv", "bake_texture"]


def _lumped_mass(X, F):
    a = 0.5 * np.linalg.norm(np.cross(X[F[:, 1]] - X[F[:, 0]], X[F[:, 2]] - X[F[:, 0]]), axis=1)
    return np.bincount(F.ravel(), weights=np.repeat(a / 3.0, 3), minlength=len(X))


def conformal_sphere(V: np.ndarray, F: np.ndarray, steps: int = 14, delta: float = 0.1, log=None) -> np.ndarray:
    ops0 = MeshOperators(V, F)
    L0 = ops0.L
    w0 = ops0.mass
    X = V - (w0[:, None] * V).sum(0) / w0.sum()
    X = X * np.sqrt(4 * np.pi / ops0.total_area)
    for it in range(steps):
        m = _lumped_mass(X, F)
        lu = spla.splu((sp.diags(m) + delta * L0).tocsc())
        X = lu.solve(m[:, None] * X)
        m = _lumped_mass(X, F)
        X -= (m[:, None] * X).sum(0) / m.sum()
        X *= np.sqrt(4 * np.pi / m.sum())
        if log:
            r = np.linalg.norm(X, axis=1)
            log(f"    cMCF step {it + 1:2d}: radius spread {r.std() / r.mean():.2e}")
    U = normalize(X)
    return mobius_center(U, w0)


def mobius_center(U: np.ndarray, w: np.ndarray, iters: int = 100, tol: float = 1e-12) -> np.ndarray:
    U = U.copy()
    for _ in range(iters):
        c = (w[:, None] * U).sum(0) / w.sum()
        if np.linalg.norm(c) < tol:
            break
        a = 0.5 * c
        aa = float(a @ a)
        D = U - a
        num = (1 - aa) * D - (D * D).sum(1, keepdims=True) * a[None, :]
        den = 1 - 2 * (U @ a) + aa * (U * U).sum(1)
        U = normalize(num / den[:, None])
    return U


def quasiconformal_dilatation(V: np.ndarray, U: np.ndarray, F: np.ndarray):
    """Per-face dilatation K = σ₁/σ₂, log area ratio (2u) and orientation flags."""

    def local2d(P):
        e1 = P[F[:, 1]] - P[F[:, 0]]
        e2 = P[F[:, 2]] - P[F[:, 0]]
        l1 = np.linalg.norm(e1, axis=1)
        u = e1 / l1[:, None]
        x2 = (e2 * u).sum(1)
        y2 = np.linalg.norm(e2 - x2[:, None] * u, axis=1)
        return l1, x2, y2

    a1, ax2, ay2 = local2d(V)
    b1, bx2, by2 = local2d(U)
    # J maps (a1,0)->(b1,0) and (ax2,ay2)->(bx2,by2):  J = Q P^{-1}
    j11 = b1 / a1
    j21 = np.zeros_like(j11)
    j12 = (bx2 - j11 * ax2) / ay2
    j22 = by2 / ay2
    s = j11 ** 2 + j12 ** 2 + j21 ** 2 + j22 ** 2
    det = j11 * j22 - j12 * j21
    disc = np.sqrt(np.maximum(s * s - 4 * det * det, 0))
    s1 = np.sqrt(0.5 * (s + disc))
    s2 = np.sqrt(np.maximum(0.5 * (s - disc), 1e-300))
    nU = np.cross(U[F[:, 1]] - U[F[:, 0]], U[F[:, 2]] - U[F[:, 0]])
    flipped = (nU * U[F].mean(1)).sum(1) <= 0
    return s1 / s2, np.log(np.maximum(det, 1e-300)), flipped


def spherical_uv(U: np.ndarray, F: np.ndarray, north: np.ndarray, east: np.ndarray):
    """Equirectangular texture coordinates with seam and pole splitting.

    Returns ``(src, UV, F2)``: the split mesh uses vertices ``src`` of the
    original mesh, texture coordinates ``UV`` and faces ``F2``.
    """
    z = normalize(np.asarray(north, float))
    x = normalize(east - np.dot(east, z) * z)
    y = np.cross(z, x)
    P = np.stack([U @ x, U @ y, U @ z], 1)
    lon = np.arctan2(P[:, 1], P[:, 0])
    u = lon / (2 * np.pi) + 0.5
    v = np.arccos(np.clip(P[:, 2], -1, 1)) / np.pi
    fu = u[F].copy()
    fv = v[F].copy()
    seam = fu.max(1) - fu.min(1) > 0.5
    fu[seam] = np.where(fu[seam] < 0.5, fu[seam] + 1.0, fu[seam])
    pole = np.abs(P[F, 2]) > 1 - 1e-12
    if pole.any():
        rows = np.nonzero(pole.any(1))[0]
        for r in rows:
            k = pole[r]
            if (~k).any():
                fu[r, k] = fu[r, ~k].mean()
    key = np.stack([F.ravel(), np.round(fu.ravel() * 1e7).astype(np.int64)], 1)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    src = uniq[:, 0]
    UV = np.zeros((len(uniq), 2))
    UV[inv, 0] = fu.ravel()
    UV[inv, 1] = fv.ravel()
    return src, UV, inv.reshape(-1, 3)


def bake_texture(UV: np.ndarray, F: np.ndarray, colors: np.ndarray, width: int = 2048, height: int = 1024) -> np.ndarray:
    """Rasterise per-vertex colours into an equirectangular texture (linear RGB, float)."""
    from .render import rasterize

    img = np.zeros((height * width, 3))
    filled = np.zeros(height * width, dtype=bool)
    for shift in (0.0, -1.0):
        xy = np.stack([(UV[:, 0] + shift) * width, UV[:, 1] * height], 1)
        tid, b0, b1, _ = rasterize(xy, np.ones(len(UV)), F, width, height)
        hit = (tid >= 0) & ~filled
        t = tid[hit]
        w0, w1 = b0[hit], b1[hit]
        img[hit] = (w0[:, None] * colors[F[t, 0]] + w1[:, None] * colors[F[t, 1]]
                    + (1 - w0 - w1)[:, None] * colors[F[t, 2]])
        filled |= hit
    img = img.reshape(height, width, 3)
    filled = filled.reshape(height, width)
    for _ in range(8):  # dilate into the gutters
        if filled.all():
            break
        acc = np.zeros_like(img)
        cnt = np.zeros((height, width))
        for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            sh_img = np.roll(img, (dy, dx), (0, 1))
            sh_f = np.roll(filled, (dy, dx), (0, 1))
            acc += sh_img * sh_f[..., None]
            cnt += sh_f
        new = (~filled) & (cnt > 0)
        img[new] = acc[new] / cnt[new][:, None]
        filled |= new
    return img
