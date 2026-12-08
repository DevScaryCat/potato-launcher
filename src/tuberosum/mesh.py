"""Triangle meshes and the nested icosphere hierarchy.

Every potato starts life as a subdivided icosahedron.  Loop-style midpoint
subdivision has a property we exploit everywhere: the vertices of level ``k``
are exactly the first ``n_k`` vertices of level ``k+1``.  A potato surface at
the finest level therefore *contains* all coarser surfaces, and a scalar field
computed cheaply on a coarse level can be prolonged to the fine level by
linear interpolation along the parent edges (a two-grid scheme).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "Mesh",
    "SphereHierarchy",
    "icosphere_hierarchy",
    "face_normals",
    "vertex_normals",
    "face_areas",
    "edges_unique",
    "normalize",
    "winding_number",
]


def normalize(v: np.ndarray, axis: int = -1, eps: float = 1e-300) -> np.ndarray:
    n = np.linalg.norm(v, axis=axis, keepdims=True)
    return v / np.maximum(n, eps)


@dataclass
class Mesh:
    """A coloured triangle mesh (units: millimetres, colours: linear RGB)."""

    vertices: np.ndarray
    faces: np.ndarray
    colors: np.ndarray | None = None
    name: str = "mesh"
    material: str = "skin"
    extras: dict = field(default_factory=dict)

    @property
    def normals(self) -> np.ndarray:
        return vertex_normals(self.vertices, self.faces)

    @property
    def n_vertices(self) -> int:
        return len(self.vertices)

    @property
    def n_faces(self) -> int:
        return len(self.faces)

    def euler_characteristic(self) -> int:
        e = len(edges_unique(self.faces))
        return self.n_vertices - e + self.n_faces


def face_normals(V: np.ndarray, F: np.ndarray, unit: bool = True) -> np.ndarray:
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    return normalize(n) if unit else n


def face_areas(V: np.ndarray, F: np.ndarray) -> np.ndarray:
    return 0.5 * np.linalg.norm(face_normals(V, F, unit=False), axis=1)


def vertex_normals(V: np.ndarray, F: np.ndarray) -> np.ndarray:
    """Area-weighted vertex normals (the weight is implicit in |cross|)."""
    fn = face_normals(V, F, unit=False)
    n = np.zeros_like(V)
    for c in range(3):
        for k in range(3):
            n[:, c] += np.bincount(F[:, k], weights=fn[:, c], minlength=len(V))
    return normalize(n)


def edges_unique(F: np.ndarray) -> np.ndarray:
    E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    return np.unique(np.sort(E, axis=1), axis=0)


# --------------------------------------------------------------------------
# Icosphere hierarchy
# --------------------------------------------------------------------------

_PHI = (1.0 + 5.0 ** 0.5) / 2.0
_ICO_V = np.array(
    [
        (-1, _PHI, 0), (1, _PHI, 0), (-1, -_PHI, 0), (1, -_PHI, 0),
        (0, -1, _PHI), (0, 1, _PHI), (0, -1, -_PHI), (0, 1, -_PHI),
        (_PHI, 0, -1), (_PHI, 0, 1), (-_PHI, 0, -1), (-_PHI, 0, 1),
    ],
    dtype=float,
)
_ICO_F = np.array(
    [
        (0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11),
        (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
        (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9),
        (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1),
    ],
    dtype=np.int64,
)


def winding_number(V: np.ndarray, F: np.ndarray, Q: np.ndarray, chunk: int = 64) -> np.ndarray:
    """Generalised winding number of a closed oriented triangle mesh at the points ``Q``.

    w(q) = (1/4π) Σ_f Ω_f(q), with the signed solid angle of each triangle from
    the Van Oosterom–Strackee formula
    tan(Ω/2) = det(a, b, c) / (|a||b||c| + (a·b)|c| + (b·c)|a| + (c·a)|b|),
    a, b, c the corners relative to q.  For an embedded surface w is 1 inside
    and 0 outside; a self-intersecting one has regions where w ∉ {0, 1}.
    """
    out = np.empty(len(Q))
    for s in range(0, len(Q), chunk):
        q = Q[s:s + chunk, None, :]
        a, b, c = V[F[:, 0]][None] - q, V[F[:, 1]][None] - q, V[F[:, 2]][None] - q
        la, lb, lc = (np.linalg.norm(x, axis=-1) for x in (a, b, c))
        det = np.einsum("pfi,pfi->pf", a, np.cross(b, c))
        den = (la * lb * lc + np.einsum("pfi,pfi->pf", a, b) * lc + np.einsum("pfi,pfi->pf", b, c) * la
               + np.einsum("pfi,pfi->pf", c, a) * lb)
        out[s:s + chunk] = (2.0 * np.arctan2(det, den)).sum(1) / (4.0 * np.pi)
    return out


@dataclass
class SphereHierarchy:
    """Nested icospheres.  ``vertices`` are unit vectors of the finest level."""

    vertices: np.ndarray
    faces: list[np.ndarray]
    counts: list[int]
    parents: list[np.ndarray]  # parents[k]: (n_{k+1}-n_k, 2) edge endpoints

    @property
    def levels(self) -> int:
        return len(self.faces) - 1

    def prolong(self, values: np.ndarray, from_level: int, to_level: int | None = None) -> np.ndarray:
        """Linear prolongation of per-vertex values from a coarse to a fine level."""
        to_level = self.levels if to_level is None else to_level
        values = np.asarray(values)
        assert len(values) == self.counts[from_level]
        for k in range(from_level, to_level):
            p = self.parents[k]
            values = np.concatenate([values, 0.5 * (values[p[:, 0]] + values[p[:, 1]])])
        return values


def icosphere_hierarchy(level: int) -> SphereHierarchy:
    V = normalize(_ICO_V.copy())
    F = _ICO_F.copy()
    # make sure the base faces are oriented outward
    c = V[F].mean(axis=1)
    if np.einsum("ij,ij->i", face_normals(V, F), c).mean() < 0:
        F = F[:, ::-1].copy()
    faces, counts, parents = [F], [len(V)], []
    for _ in range(level):
        m = len(F)
        E = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
        uniq, inv = np.unique(np.sort(E, axis=1), axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        n = len(V)
        V = np.vstack([V, normalize(V[uniq[:, 0]] + V[uniq[:, 1]])])
        a = inv[:m] + n          # midpoint of edge (0,1)
        b = inv[m:2 * m] + n     # midpoint of edge (1,2)
        cc = inv[2 * m:] + n     # midpoint of edge (2,0)
        F = np.vstack(
            [
                np.stack([F[:, 0], a, cc], 1),
                np.stack([F[:, 1], b, a], 1),
                np.stack([F[:, 2], cc, b], 1),
                np.stack([a, b, cc], 1),
            ]
        )
        faces.append(F)
        counts.append(len(V))
        parents.append(uniq)
    return SphereHierarchy(vertices=V, faces=faces, counts=counts, parents=parents)
