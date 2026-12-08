"""Discrete differential geometry: exact identities and convergence on known surfaces."""

import numpy as np
import pytest

from conftest import sphere
from potato_launcher.dec import HeatGeodesics, MeshOperators, principal_curvatures


def test_gauss_bonnet_exact(lumpy):
    V, F = lumpy
    assert abs(MeshOperators(V, F).angle_defect().sum() - 4 * np.pi) < 1e-10


def test_cotan_laplacian_symmetric_psd_constant_kernel(lumpy):
    ops = MeshOperators(*lumpy)
    L = ops.L
    assert abs(L - L.T).max() < 1e-12
    assert np.abs(L @ np.ones(ops.n)).max() < 1e-10
    x = np.random.default_rng(0).standard_normal(ops.n)
    assert x @ (L @ x) > 0


def test_divergence_theorem(lumpy):
    ops = MeshOperators(*lumpy)
    f = np.random.default_rng(1).standard_normal(ops.n)
    assert abs(ops.divergence(ops.gradient(f)).sum()) < 1e-9


@pytest.mark.parametrize("R", [0.5, 3.0])
def test_sphere_curvatures_and_willmore(R):
    U, F = sphere(5)
    ops = MeshOperators(R * U, F)
    H = ops.mean_curvature()
    assert abs(np.median(H) - 1 / R) < 0.01 / R
    assert abs(ops.willmore_energy() / (4 * np.pi) - 1) < 2e-3      # scale invariant
    k1, k2, _, _ = principal_curvatures(R * U, F)
    assert abs(np.median(k1) - 1 / R) < 0.02 / R and abs(np.median(k2) - 1 / R) < 0.02 / R


def test_willmore_inequality_and_ellipsoid_curvature():
    U, F = sphere(5)
    a, b, c = 3.0, 2.0, 1.0
    X = U * np.array([a, b, c])
    assert MeshOperators(X, F).willmore_energy() > 4 * np.pi
    k1, k2, d1, _ = principal_curvatures(X, F)
    i = int(np.argmax(X[:, 0]))                     # at (a, 0, 0): κ = a/c², a/b²
    assert abs(k1[i] - a / c**2) < 0.06 * a / c**2
    assert abs(k2[i] - a / b**2) < 0.06 * a / b**2
    assert abs(d1[i][2]) > 0.95                     # max curvature direction is along the short axis


def test_heat_method_geodesics_on_sphere():
    U, F = sphere(5)
    ops = MeshOperators(U, F)
    src = int(np.argmax(U[:, 2]))
    d = HeatGeodesics(ops).distance([src])
    exact = np.arccos(np.clip(U @ U[src], -1, 1))
    assert d[src] == pytest.approx(0, abs=1e-9)
    assert np.mean(np.abs(d - exact)) / np.pi < 0.01
