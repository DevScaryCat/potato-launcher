"""Tangent fields: holonomy, Poincaré–Hopf (vector and line fields), Banchoff, umbilics, log maps."""

import numpy as np
import pytest

from conftest import sphere
from potato_launcher.connection import Connection, banchoff_indices, curvature_line_field, wrap_angle
from potato_launcher.dec import HeatGeodesics, MeshOperators
from potato_launcher.random_fields import real_sph_harm


@pytest.fixture(scope="module")
def conn(lumpy):
    return Connection(MeshOperators(*lumpy))


def test_transport_antisymmetric(conn):
    back = conn._rec(conn.rec_j, conn.rec_v)
    assert np.abs(wrap_angle(conn.rho + conn.rho[back])).max() < 1e-9


def test_total_holonomy_is_two_pi_chi(conn):
    assert abs(conn.face_holonomy().sum() - 4 * np.pi) < 1e-9


def test_poincare_hopf_gradient_field(lumpy, conn):
    V, F = lumpy
    ops = conn.ops
    f = real_sph_harm(4, V / np.linalg.norm(V, axis=1, keepdims=True)) @ np.random.default_rng(3).standard_normal(25)
    z = conn.field_from_ambient(ops.vertex_gradient(f), ops.vertex_normal)
    ind = conn.face_indices(z)
    assert ind.sum() == 2
    assert np.count_nonzero(ind) >= 2


@pytest.mark.parametrize("n", [1, 2, 3, 4])
def test_poincare_hopf_any_n_direction_field(conn, n):
    """Exact for *every* assignment of directions: edge terms cancel, Σ K_f = 2πχ."""
    z = np.exp(1j * n * np.random.default_rng(n).uniform(0, 2 * np.pi, conn.n))
    ind = conn.face_indices(z, n=n)
    assert ind.sum() == pytest.approx(2.0, abs=1e-9)
    assert np.allclose(ind * n, np.round(ind * n))


def test_banchoff_random_function(conn):
    f = np.random.default_rng(7).standard_normal(conn.n)
    assert banchoff_indices(conn, f).sum() == 2


def test_banchoff_height_on_ellipsoid():
    U, F = sphere(4)
    X = U * np.array([1.5, 1.0, 0.7])
    bi = banchoff_indices(Connection(MeshOperators(X, F), factorize=False), X[:, 2])
    assert (bi == 1).sum() == 2 and (bi < 0).sum() == 0


def test_umbilics_of_triaxial_ellipsoid():
    """Exactly four umbilics, each of index +½, at the classical points
    (±a√((a²−b²)/(a²−c²)), 0, ±c√((b²−c²)/(a²−c²))) for a > b > c."""
    a, b, c = 1.5, 1.0, 0.7
    U, F = sphere(5)
    X = U * np.array([a, b, c])
    _, ind, _ = curvature_line_field(Connection(MeshOperators(X, F), factorize=False))
    sing = np.nonzero(ind)[0]
    assert len(sing) == 4 and np.allclose(ind[sing], 0.5)
    ex, ez = np.sqrt((a * a - b * b) / (a * a - c * c)), np.sqrt((b * b - c * c) / (a * a - c * c))
    pred = np.array([[sx * a * ex, 0.0, sz * c * ez] for sx in (1, -1) for sz in (1, -1)])
    cen = X[F[sing]].mean(1)
    assert np.linalg.norm(cen[:, None] - pred[None], axis=2).min(0).max() < 0.01


def test_log_map_on_sphere():
    U, F = sphere(5)
    ops = MeshOperators(U, F)
    c = Connection(ops)
    src = int(np.argmax(U[:, 2]))
    d = HeatGeodesics(ops).distance([src])
    lg = c.log_map(src, 0.0, d)
    theta = np.arccos(np.clip(U[:, 2], -1, 1))
    phi = np.arctan2(U[:, 1], U[:, 0])
    sel = (theta > 0.3) & (theta < 2.5)
    off = np.angle(np.mean(np.exp(1j * (np.angle(lg[sel]) - phi[sel]))))
    err = np.abs(wrap_angle(np.angle(lg[sel]) - phi[sel] - off))
    assert np.degrees(np.median(err)) < 1.5
    assert np.mean(np.abs(np.abs(lg[sel]) - theta[sel]) / theta[sel]) < 0.02
