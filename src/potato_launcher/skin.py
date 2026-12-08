"""Skin: fracture networks, Turing patterns, blue-noise lenticels, colour.

Russet netting – a fracture network
-----------------------------------
A russet skin is a corky periderm that *cracks* as the tuber expands; the
fissures fill with suberised cork and form a reticulate net.  We model it as a
Poisson–Voronoi tessellation on the surface: seeds form a Poisson point process
whose intensity is proportional to the local areal growth strain
``ε = dA_tuber / dA_young`` (more expansion → more cracks), and the crack
indicator is a function of ``F₂ − F₁`` (difference of the distances to the two
nearest seeds), which vanishes exactly on the Voronoi edges.  Two hierarchical
levels (primary/secondary cracks) and a smooth domain warp give the irregular
look of sequential fracture.

Turing patterns (optional)
--------------------------
Gray–Scott reaction–diffusion integrated on the surface with ``Δ ≈ −M⁻¹L``
(Gray & Scott 1984; Pearson 1993).  Kept as an alternative skin model.

Lenticels
---------
Poisson-disk points by weighted sample elimination (Yuksel 2015).
"""

from __future__ import annotations

import heapq

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

from .dec import MeshOperators, surface_area_samples

__all__ = [
    "srgb_to_linear", "linear_to_srgb", "smoothstep", "gray_scott", "sample_elimination",
    "voronoi_fracture", "inhomogeneous_poisson",
]


def srgb_to_linear(c) -> np.ndarray:
    c = np.asarray(c, dtype=float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def linear_to_srgb(c) -> np.ndarray:
    c = np.clip(np.asarray(c, dtype=float), 0.0, 1.0)
    return np.where(c <= 0.0031308, 12.92 * c, 1.055 * c ** (1 / 2.4) - 0.055)


def smoothstep(e0, e1, x):
    t = np.clip((x - e0) / (e1 - e0), 0.0, 1.0)
    return t * t * (3 - 2 * t)


# ---------------------------------------------------------------------------
# fracture network
# ---------------------------------------------------------------------------

def inhomogeneous_poisson(V, F, intensity_per_vertex, rng):
    """Poisson process on a mesh with intensity λ(x) (per mm²), by thinning.

    Draw a homogeneous process with the maximal rate, then keep each point with
    probability λ(x)/λ_max (Lewis–Shedler thinning).
    """
    lam = np.asarray(intensity_per_vertex, float)
    lam_max = float(lam.max())
    A = 0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1).sum()
    n = rng.poisson(lam_max * A)
    P, f, b = surface_area_samples(V, F, n, rng)
    lam_p = (b * lam[F[f]]).sum(1)
    keep = rng.random(n) < lam_p / lam_max
    return P[keep]


def voronoi_fracture(Xq: np.ndarray, seeds: np.ndarray, width: float) -> np.ndarray:
    """Crack indicator in [0,1] from the Voronoi edges of ``seeds`` (1 on an edge)."""
    if len(seeds) < 2:
        return np.zeros(len(Xq))
    d, _ = cKDTree(seeds).query(Xq, k=2)
    gap = d[:, 1] - d[:, 0]
    return 1.0 - smoothstep(0.0, width, gap)


# ---------------------------------------------------------------------------
# Turing patterns
# ---------------------------------------------------------------------------

def _lambda_max(ops: MeshOperators, iters: int = 40) -> float:
    """Largest eigenvalue of M⁻¹L by power iteration (for the explicit time step)."""
    x = np.random.default_rng(1).standard_normal(ops.n)
    minv = 1.0 / ops.mass
    lam = 1.0
    for _ in range(iters):
        y = minv * (ops.L @ x)
        lam = float(np.linalg.norm(y) / np.linalg.norm(x))
        x = y / np.linalg.norm(y)
    return lam


def gray_scott(
    ops: MeshOperators,
    rng: np.random.Generator,
    cell_size: float = 3.0,
    feed: float = 0.039,
    kill: float = 0.058,
    t_end: float = 2500.0,
    callback=None,
) -> np.ndarray:
    """Gray–Scott on the surface; returns the activator ``v``.

    Seeds are disks of radius ≈ cell/2 around a blue-noise point set, so the
    pattern nucleates everywhere at once instead of invading from a few spots.
    """
    scale = (cell_size / 11.0) ** 2          # Du = 0.2097 on a unit grid → wavelength ≈ 11 cells
    Du, Dv = 0.2097 * scale, 0.105 * scale
    lam = _lambda_max(ops)
    dt = min(1.0, 1.6 / (Du * lam))
    n = ops.n
    A = (sp.diags(1.0 / ops.mass) @ ops.L).astype(np.float32).tocsr()   # −Δ ≈ M⁻¹L
    W = np.zeros((n, 2), dtype=np.float32)
    W[:, 0] = 1.0
    area = float(ops.mass.sum())
    k = max(8, int(area / (2.0 * cell_size) ** 2))
    seeds, _, _ = surface_area_samples(ops.V, ops.F, k, rng)
    d, _ = cKDTree(seeds).query(ops.V)
    m = d < 0.5 * cell_size
    W[m, 0] = 0.5
    W[m, 1] = 0.25 + 0.05 * rng.random(int(m.sum()))
    Df, Dg = np.float32(dt * Du), np.float32(dt * Dv)
    dtf, f32, fk = np.float32(dt), np.float32(feed), np.float32(feed + kill)
    steps = int(np.ceil(t_end / dt))
    for it in range(steps):
        lap = A @ W
        u, v = W[:, 0], W[:, 1]
        uvv = u * v * v
        du = -Df * lap[:, 0] + dtf * (f32 * (1.0 - u) - uvv)
        dv = -Dg * lap[:, 1] + dtf * (uvv - fk * v)
        u += du
        v += dv
        if callback is not None and it % 200 == 0:
            callback(it, steps)
    return W[:, 1].astype(float)


# ---------------------------------------------------------------------------
# blue noise
# ---------------------------------------------------------------------------

def sample_elimination(
    V: np.ndarray,
    F: np.ndarray,
    n_target: int,
    rng: np.random.Generator,
    oversample: int = 5,
    alpha: float = 8.0,
) -> np.ndarray:
    """Poisson-disk points on a mesh via Yuksel's weighted sample elimination."""
    if n_target <= 0:
        return np.zeros((0, 3))
    P, _, _ = surface_area_samples(V, F, n_target * oversample, rng)
    A = 0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1).sum()
    r_max = np.sqrt(A / (2.0 * np.sqrt(3.0) * n_target))   # hexagonal packing radius
    d_lim = 2.0 * r_max
    tree = cKDTree(P)
    neigh = tree.query_ball_point(P, d_lim)
    w = np.zeros(len(P))
    for i, nb in enumerate(neigh):
        if len(nb) > 1:
            d = np.linalg.norm(P[nb] - P[i], axis=1)
            w[i] = ((1.0 - np.minimum(d, d_lim) / d_lim) ** alpha).sum() - 1.0
    alive = np.ones(len(P), dtype=bool)
    heap = [(-w[i], i) for i in range(len(P))]
    heapq.heapify(heap)
    remaining = len(P)
    while remaining > n_target and heap:
        negw, i = heapq.heappop(heap)
        if not alive[i] or -negw != w[i]:
            continue  # stale entry
        alive[i] = False
        remaining -= 1
        for j in neigh[i]:
            if j != i and alive[j]:
                d = min(np.linalg.norm(P[j] - P[i]), d_lim)
                w[j] -= (1.0 - d / d_lim) ** alpha
                heapq.heappush(heap, (-w[j], j))
    return P[alive]
