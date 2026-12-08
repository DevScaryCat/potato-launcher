"""Space curves: rotation-minimising frames and thin tubes for drawing curves.

The tubes are used only to *draw* curves on a potato (geodesics, spirals,
lines of curvature).  Their rings are carried by rotation-minimising frames
computed with the double reflection method (Wang, Jüttler, Zheng & Liu,
ACM TOG 2008), so a tube does not twist about its own axis.
"""

from __future__ import annotations

import numpy as np

from .mesh import Mesh, normalize

__all__ = ["rotation_minimizing_frames", "tube_mesh"]


def _perp(t: np.ndarray) -> np.ndarray:
    a = np.array([0.0, 0.0, 1.0]) if abs(t[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = a - np.dot(a, t) * t
    return u / np.linalg.norm(u)


def rotation_minimizing_frames(P: np.ndarray, r0: np.ndarray | None = None):
    """Double-reflection RMF (Wang et al. 2008). Returns tangents T, normals R, binormals S."""
    T = np.zeros_like(P)
    T[1:-1] = P[2:] - P[:-2]
    T[0] = P[1] - P[0]
    T[-1] = P[-1] - P[-2]
    T = normalize(T)
    R = np.zeros_like(P)
    R[0] = _perp(T[0]) if r0 is None else normalize(r0 - np.dot(r0, T[0]) * T[0])
    for i in range(len(P) - 1):
        v1 = P[i + 1] - P[i]
        c1 = float(np.dot(v1, v1))
        if c1 < 1e-24:
            R[i + 1] = R[i]
            continue
        rL = R[i] - (2.0 / c1) * np.dot(v1, R[i]) * v1
        tL = T[i] - (2.0 / c1) * np.dot(v1, T[i]) * v1
        v2 = T[i + 1] - tL
        c2 = float(np.dot(v2, v2))
        R[i + 1] = rL if c2 < 1e-24 else rL - (2.0 / c2) * np.dot(v2, rL) * v2
    S = np.cross(T, R)
    return T, R, S


def tube_mesh(P: np.ndarray, radius: float, color, n_around: int = 7, name: str = "curve") -> Mesh:
    """A closed tube of constant ``radius`` around the polyline ``P`` (flat end caps)."""
    T, R, S = rotation_minimizing_frames(P)
    na = n_around
    phi = 2 * np.pi * np.arange(na) / na
    ring = np.cos(phi)[None, :, None] * R[:, None, :] + np.sin(phi)[None, :, None] * S[:, None, :]
    V = (P[:, None, :] + radius * ring).reshape(-1, 3)
    k = len(P)
    ii, jj = np.meshgrid(np.arange(k - 1), np.arange(na), indexing="ij")
    a = ii * na + jj
    b = ii * na + (jj + 1) % na
    c = (ii + 1) * na + jj
    d = (ii + 1) * na + (jj + 1) % na
    F = [np.stack([a, b, d], -1).reshape(-1, 3), np.stack([a, d, c], -1).reshape(-1, 3)]
    j = np.arange(na)
    i0, i1 = len(V), len(V) + 1                       # cap centres
    V = np.concatenate([V, P[:1], P[-1:]])
    F.append(np.stack([j, np.full(na, i0), (j + 1) % na], 1))
    last = (k - 1) * na
    F.append(np.stack([last + j, last + (j + 1) % na, np.full(na, i1)], 1))
    C = np.tile(np.asarray(color, dtype=float), (len(V), 1))
    return Mesh(V, np.concatenate(F).astype(np.int64), C, name=name, material="ink")
