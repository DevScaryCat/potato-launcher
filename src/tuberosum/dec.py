"""Discrete differential geometry on triangle meshes.

Conventions
-----------
``L`` is the *positive semi-definite* cotangent Laplacian (Pinkall & Polthier
1993; Meyer et al. 2003)::

    (L u)_i = 1/2 * sum_j (cot a_ij + cot b_ij) (u_i - u_j)

so ``L ≈ -M Δ`` where ``M`` is the lumped (barycentric) mass matrix and ``Δ``
the Laplace–Beltrami operator.  Weak forms of PDEs are written with ``L`` and
``M`` throughout the code base.
"""

from __future__ import annotations

from functools import cached_property

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .mesh import face_normals, normalize, vertex_normals

__all__ = ["principal_curvatures", "MeshOperators", "SPDSolver", "HeatGeodesics"]


class SPDSolver:
    """Solve ``A x = b`` for a sparse SPD matrix.

    Small systems are factorised once (SuperLU); large ones use a
    Jacobi-preconditioned conjugate gradient, which keeps memory bounded on
    laptops.  Shifted Laplacians ``κ²M + L`` (SPDE fields, heat flow) are well
    conditioned, so CG converges in a few dozen iterations.
    """

    def __init__(self, A: sp.spmatrix, direct_limit: int = 70_000, rtol: float = 1e-9):
        self.A = A.tocsc()
        self.n = A.shape[0]
        self.rtol = rtol
        if self.n <= direct_limit:
            self._lu = spla.splu(self.A)
            self._dinv = None
        else:
            self._lu = None
            self.A = self.A.tocsr()
            self._dinv = 1.0 / self.A.diagonal()

    def __call__(self, b: np.ndarray) -> np.ndarray:
        if self._lu is not None:
            return self._lu.solve(np.asarray(b, dtype=float))
        dinv = self._dinv
        M = spla.LinearOperator(self.A.shape, matvec=lambda x: dinv * x)
        x, info = spla.cg(self.A, b, rtol=self.rtol, maxiter=5000, M=M)
        if info > 0:
            raise RuntimeError(f"CG did not converge ({info} iterations)")
        return x


class MeshOperators:
    """Cached geometric operators of a fixed triangle mesh."""

    def __init__(self, V: np.ndarray, F: np.ndarray):
        self.V = np.asarray(V, dtype=float)
        self.F = np.asarray(F, dtype=np.int64)
        self.n = len(self.V)
        v0, v1, v2 = self.V[self.F[:, 0]], self.V[self.F[:, 1]], self.V[self.F[:, 2]]
        self._set_faces(np.stack([v2 - v1, v0 - v2, v1 - v0], axis=1))

    def _set_faces(self, e: np.ndarray) -> None:
        """Per-face geometry from the edge vectors ``e[:, k]`` opposite corner ``k``."""
        self.e = e                                              # (m,3,3)
        cr = np.cross(self.e[:, 2], -self.e[:, 1])
        self.dbl_area = np.linalg.norm(cr, axis=1)
        self.face_normal = cr / np.maximum(self.dbl_area, 1e-300)[:, None]
        e0, e1, e2 = self.e[:, 0], self.e[:, 1], self.e[:, 2]
        d = np.maximum(self.dbl_area, 1e-300)
        self.cot = np.stack(
            [
                np.einsum("ij,ij->i", e2, -e1) / d,
                np.einsum("ij,ij->i", e0, -e2) / d,
                np.einsum("ij,ij->i", e1, -e0) / d,
            ],
            axis=1,
        )

    # -- basic quantities --------------------------------------------------
    @cached_property
    def face_area(self) -> np.ndarray:
        return 0.5 * self.dbl_area

    @cached_property
    def mass(self) -> np.ndarray:
        """Lumped barycentric vertex areas (diagonal of M)."""
        return np.bincount(self.F.ravel(), weights=np.repeat(self.face_area / 3.0, 3), minlength=self.n)

    @cached_property
    def M(self) -> sp.dia_matrix:
        return sp.diags(self.mass)

    @cached_property
    def L(self) -> sp.csr_matrix:
        i, j, k = self.F[:, 0], self.F[:, 1], self.F[:, 2]
        c = 0.5 * self.cot
        rows = np.concatenate([j, k, k, i, i, j])
        cols = np.concatenate([k, j, i, k, j, i])
        w = np.concatenate([c[:, 0], c[:, 0], c[:, 1], c[:, 1], c[:, 2], c[:, 2]])
        W = sp.csr_matrix((w, (rows, cols)), shape=(self.n, self.n))
        return (sp.diags(np.asarray(W.sum(axis=1)).ravel()) - W).tocsr()

    @cached_property
    def mean_edge_length(self) -> float:
        return float(np.linalg.norm(self.e, axis=2).mean())

    @cached_property
    def vertex_normal(self) -> np.ndarray:
        return vertex_normals(self.V, self.F)

    @property
    def total_area(self) -> float:
        return float(self.face_area.sum())

    # -- calculus ----------------------------------------------------------
    def gradient(self, u: np.ndarray) -> np.ndarray:
        """Per-face gradient of a piecewise-linear function."""
        N = self.face_normal
        g = sum(u[self.F[:, k], None] * np.cross(N, self.e[:, k]) for k in range(3))
        return g / np.maximum(self.dbl_area, 1e-300)[:, None]

    def vertex_gradient(self, u: np.ndarray) -> np.ndarray:
        """Area-weighted average of incident face gradients, projected to the tangent plane."""
        g = self.gradient(u) * self.face_area[:, None]
        out = np.zeros((self.n, 3))
        for c in range(3):
            for k in range(3):
                out[:, c] += np.bincount(self.F[:, k], weights=g[:, c], minlength=self.n)
        n = self.vertex_normal
        out -= np.einsum("ij,ij->i", out, n)[:, None] * n
        return out / np.maximum(self.mass, 1e-300)[:, None] / 3.0

    def divergence(self, X: np.ndarray) -> np.ndarray:
        """Integrated divergence of a per-face vector field (Crane et al. 2013, eq. 4)."""
        e0, e1, e2 = self.e[:, 0], self.e[:, 1], self.e[:, 2]
        c0, c1, c2 = self.cot[:, 0], self.cot[:, 1], self.cot[:, 2]
        dot = lambda a: np.einsum("ij,ij->i", a, X)  # noqa: E731
        # corner 0: edges to v1 (= e2, opposite angle at 2) and to v2 (= -e1, opposite angle at 1)
        d0 = 0.5 * (c2 * dot(e2) + c1 * dot(-e1))
        d1 = 0.5 * (c0 * dot(e0) + c2 * dot(-e2))
        d2 = 0.5 * (c1 * dot(e1) + c0 * dot(-e0))
        out = np.zeros(self.n)
        for k, d in enumerate((d0, d1, d2)):
            out += np.bincount(self.F[:, k], weights=d, minlength=self.n)
        return out

    # -- curvature & invariants ---------------------------------------------
    def mean_curvature(self) -> np.ndarray:
        """Signed mean curvature H (positive on convex parts), from ``L x = 2 H n M``."""
        Hn = (self.L @ self.V) / np.maximum(self.mass, 1e-300)[:, None] / 2.0
        return np.einsum("ij,ij->i", Hn, self.vertex_normal)

    def angle_defect(self) -> np.ndarray:
        """Discrete Gaussian curvature (integrated): 2π − Σ corner angles."""
        ang = np.arctan2(1.0, self.cot)  # angle = arccot
        ang = np.where(ang < 0, ang + np.pi, ang)
        s = np.zeros(self.n)
        for k in range(3):
            s += np.bincount(self.F[:, k], weights=ang[:, k], minlength=self.n)
        return 2.0 * np.pi - s

    def volume(self) -> float:
        v0, v1, v2 = self.V[self.F[:, 0]], self.V[self.F[:, 1]], self.V[self.F[:, 2]]
        return float(np.einsum("ij,ij->i", v0, np.cross(v1, v2)).sum() / 6.0)

    def willmore_energy(self) -> float:
        H = self.mean_curvature()
        return float((H ** 2 * self.mass).sum())


class HeatGeodesics:
    """Geodesic distance by the heat method (Crane, Weischedel & Wardetzky 2013).

    1. integrate heat flow ``(M + tL) u = δ_γ`` for a short time ``t = h²``;
    2. normalise the gradient: ``X = -∇u / |∇u|``;
    3. solve the Poisson problem ``L φ = -∇·X`` and shift so that φ(γ) = 0.

    Both matrices are factorised once, so every additional source set costs two
    back-substitutions.
    """

    def __init__(self, ops: MeshOperators, t_factor: float = 1.0):
        self.ops = ops
        h = ops.mean_edge_length
        self.t = t_factor * h * h
        self._heat = SPDSolver(ops.M + self.t * ops.L)
        eps = 1e-8 * float(ops.L.diagonal().mean()) / float(ops.mass.mean())
        self._poisson = SPDSolver(ops.L + eps * ops.M)

    def distance(self, sources) -> np.ndarray:
        sources = np.atleast_1d(np.asarray(sources, dtype=np.int64))
        u0 = np.zeros(self.ops.n)
        u0[sources] = 1.0
        u = self._heat(u0)
        g = self.ops.gradient(u)
        X = -normalize(g)
        div = self.ops.divergence(X)
        phi = self._poisson(-div)
        phi -= phi[sources].min()
        return np.maximum(phi, 0.0)


def tangent_frame(normal: np.ndarray, toward: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Orthonormal tangent pair (e1, e2) with e1 ∥ projection of ``toward``."""
    t = toward - np.dot(toward, normal) * normal
    if np.linalg.norm(t) < 1e-9:
        a = np.array([1.0, 0, 0]) if abs(normal[0]) < 0.9 else np.array([0, 1.0, 0])
        t = a - np.dot(a, normal) * normal
    e1 = t / np.linalg.norm(t)
    e2 = np.cross(normal, e1)
    return e1, e2


def surface_area_samples(V: np.ndarray, F: np.ndarray, n: int, rng: np.random.Generator):
    """Area-uniform random points on a mesh: (points, face index, barycentrics)."""
    fn = face_normals(V, F, unit=False)
    A = 0.5 * np.linalg.norm(fn, axis=1)
    f = rng.choice(len(F), size=n, p=A / A.sum())
    r1, r2 = rng.random(n), rng.random(n)
    s = np.sqrt(r1)
    b = np.stack([1 - s, s * (1 - r2), s * r2], axis=1)
    P = np.einsum("ij,ijk->ik", b, V[F[f]])
    return P, f, b


def _rotate_frame(u, v, new_n):
    """Rotate tangent frames (u, v) about u × v so that their normal becomes ``new_n`` (Rusinkiewicz)."""
    old_n = np.cross(u, v)
    nd = np.einsum("ij,ij->i", old_n, new_n)[:, None]
    perp = new_n - nd * old_n
    dperp = (old_n + new_n) / np.maximum(1 + nd, 1e-12)
    return (u - dperp * np.einsum("ij,ij->i", perp, u)[:, None],
            v - dperp * np.einsum("ij,ij->i", perp, v)[:, None])


def principal_curvatures(V: np.ndarray, F: np.ndarray, N: np.ndarray | None = None):
    """Principal curvatures and directions per vertex (Rusinkiewicz 2004).

    For every face the second fundamental form ``II = [[a, b], [b, c]]`` in
    an orthonormal face frame is the least-squares solution of
    ``II(e_k) = Δn_k`` over its three edges (normal variation along the edge).
    The face tensors are rotated into each vertex's tangent frame and averaged
    with corner-area weights.  Outward normals: convex ⇒ κ > 0.

    Returns ``k1 ≥ k2`` and unit directions ``d1`` (of k1) and ``d2 = n × d1``.
    """
    if N is None:
        N = vertex_normals(V, F)
    P = [V[F[:, k]] for k in range(3)]
    Nn = [N[F[:, k]] for k in range(3)]
    e = [P[2] - P[1], P[0] - P[2], P[1] - P[0]]
    dn = [Nn[2] - Nn[1], Nn[0] - Nn[2], Nn[1] - Nn[0]]
    fn = np.cross(e[2], -e[1])
    area = 0.5 * np.linalg.norm(fn, axis=1)
    w = fn / np.maximum(2 * area, 1e-300)[:, None]
    u = normalize(e[0])
    v = np.cross(w, u)
    A = np.zeros((len(F), 3, 3))
    rhs = np.zeros((len(F), 3))
    for k in range(3):
        eu, ev = np.einsum("ij,ij->i", e[k], u), np.einsum("ij,ij->i", e[k], v)
        du, dv = np.einsum("ij,ij->i", dn[k], u), np.einsum("ij,ij->i", dn[k], v)
        A[:, 0, 0] += eu * eu
        A[:, 0, 1] += eu * ev
        A[:, 1, 1] += eu * eu + ev * ev
        A[:, 1, 2] += eu * ev
        A[:, 2, 2] += ev * ev
        rhs += np.stack([du * eu, du * ev + dv * eu, dv * ev], 1)
    A[:, 1, 0], A[:, 2, 1] = A[:, 0, 1], A[:, 1, 2]
    abc = np.linalg.solve(A, rhs[..., None])[..., 0]

    # vertex frames
    n = len(V)
    up = np.cross(N, np.where(np.abs(N[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]]))
    up = normalize(up)
    vp = np.cross(N, up)
    T = np.zeros((n, 3))                     # accumulated (E, F, G) in the vertex frames
    wsum = np.zeros(n)
    for k in range(3):
        idx = F[:, k]
        ru, rv = _rotate_frame(up[idx], vp[idx], w)
        uu, uv = np.einsum("ij,ij->i", ru, u), np.einsum("ij,ij->i", ru, v)
        vu, vv = np.einsum("ij,ij->i", rv, u), np.einsum("ij,ij->i", rv, v)
        a, b, c = abc[:, 0], abc[:, 1], abc[:, 2]
        E = a * uu * uu + 2 * b * uu * uv + c * uv * uv
        Fm = a * uu * vu + b * (uu * vv + uv * vu) + c * uv * vv
        G = a * vu * vu + 2 * b * vu * vv + c * vv * vv
        wt = area / 3.0
        for col, val in enumerate((E, Fm, G)):
            T[:, col] += np.bincount(idx, weights=wt * val, minlength=n)
        wsum += np.bincount(idx, weights=wt, minlength=n)
    E, Fm, G = (T / np.maximum(wsum, 1e-300)[:, None]).T
    mean = 0.5 * (E + G)
    rad = np.hypot(0.5 * (E - G), Fm)
    th = 0.5 * np.arctan2(2 * Fm, E - G)
    d1 = np.cos(th)[:, None] * up + np.sin(th)[:, None] * vp
    return mean + rad, mean - rad, d1, np.cross(N, d1)
