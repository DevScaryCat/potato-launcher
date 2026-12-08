"""Random fields, diffeomorphic flows and rotation-minimising frames."""

import numpy as np
import pytest

from conftest import sphere
from potato_launcher.dec import MeshOperators
from potato_launcher.flow import KernelField, flow, growth_source, random_rkhs_field
from potato_launcher.random_fields import MaternSampler, gaussian_random_sphere, real_sph_harm
from potato_launcher.curves import rotation_minimizing_frames, tube_mesh


def test_spherical_harmonics_orthonormal():
    U, F = sphere(5)
    w = MeshOperators(U, F).mass
    Y = real_sph_harm(6, U)
    G = Y.T @ (w[:, None] * Y)
    assert np.abs(G - np.eye(len(G))).max() < 0.02


def test_gaussian_random_sphere_is_lognormal_with_unit_mean():
    U, _ = sphere(3)
    r = np.stack([gaussian_random_sphere(U, np.random.default_rng(s), 0.2) for s in range(300)])
    assert np.all(r > 0)
    assert abs(r.mean() - 1) < 0.01


def test_matern_normalisation_and_orders(lumpy):
    ops = MeshOperators(*lumpy)
    s = MaternSampler(ops)
    w = ops.mass / ops.mass.sum()
    for nu in (1, 3, 5):
        x = s.sample(np.random.default_rng(nu), 0.8, nu=nu)
        assert abs((w * x).sum()) < 1e-9 and abs((w * x * x).sum() - 1) < 1e-9
    with pytest.raises(ValueError):
        s.sample(np.random.default_rng(0), 0.8, nu=2)


def test_matern_smoothness_increases_with_nu(lumpy):
    ops = MeshOperators(*lumpy)
    s = MaternSampler(ops)
    dirichlet = [np.mean([s.sample(np.random.default_rng(k), 0.8, nu=nu) @ (ops.L @ s.sample(
        np.random.default_rng(k), 0.8, nu=nu)) for k in range(5)]) for nu in (1, 3, 5)]
    assert dirichlet[0] > dirichlet[1] > dirichlet[2]


def _jacobian_dets(field, h=1e-3):
    g = np.linspace(-1.2, 1.2, 9)
    P = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    J = np.stack([(flow(P + h * e, field, steps=24) - flow(P - h * e, field, steps=24)) / (2 * h)
                  for e in np.eye(3)], 2)
    return np.linalg.det(J)


def test_rkhs_flow_is_orientation_preserving():
    rng = np.random.default_rng(5)
    fld = random_rkhs_field(rng, -np.ones(3), np.ones(3), width=0.6, n_side=4)
    fld.push *= 0.4
    assert _jacobian_dets(fld).min() > 0


def test_flow_is_reversible():
    rng = np.random.default_rng(6)
    fld = random_rkhs_field(rng, -np.ones(3), np.ones(3), width=0.6, n_side=3)
    fld.push *= 0.3
    X = rng.uniform(-1, 1, (200, 3))
    Y = flow(X, fld, steps=32)
    back = KernelField(fld.centers, fld.widths, -fld.push, -fld.expand, fld.kernel)
    assert np.abs(flow(Y, back, steps=32) - X).max() < 1e-6


def test_growth_field_liouville_and_compact_support():
    U, F = sphere(4)
    c, n = U[0], U[0]
    fld = growth_source(c, n, radius=0.3, height=0.12)
    assert fld.divergence(c[None, :] - 0.1 * n)[0] > 0
    X = flow(U, fld)
    assert MeshOperators(X, F).volume() > MeshOperators(U, F).volume()
    far = np.linalg.norm(U - fld.centers[0], axis=1) > fld.widths[0] * 1.001
    assert np.abs(X[far] - U[far]).max() == 0.0


def test_rotation_minimizing_frames():
    s = np.linspace(0, 4 * np.pi, 400)
    P = np.stack([np.cos(s), np.sin(s), 0.3 * s], 1)
    T, R, S = rotation_minimizing_frames(P)
    assert np.abs(np.einsum("ij,ij->i", T, R)).max() < 1e-9
    assert np.abs(np.linalg.norm(R, axis=1) - 1).max() < 1e-9
    # RMF has zero angular velocity about the tangent: R' is parallel to T
    dR = np.diff(R, axis=0)
    Tm = 0.5 * (T[1:] + T[:-1])
    perp = dR - np.einsum("ij,ij->i", dR, Tm)[:, None] * Tm
    assert np.linalg.norm(perp, axis=1).max() < 1e-3 * np.linalg.norm(dR, axis=1).max() + 1e-6


def test_tube_is_a_closed_surface():
    s = np.linspace(0, 3, 60)
    P = np.stack([np.cos(s), np.sin(s), 0.2 * s], 1)
    m = tube_mesh(P, 0.05, (1.0, 1.0, 1.0), n_around=7)
    ops = MeshOperators(m.vertices, m.faces)
    assert m.n_vertices - 3 * m.n_faces // 2 + m.n_faces == 2           # χ = 2
    area = 0.5 * 7 * 0.05 ** 2 * np.sin(2 * np.pi / 7)                    # the regular heptagon section
    length = np.linalg.norm(np.diff(P, axis=0), axis=1).sum()
    assert ops.volume() == pytest.approx(area * length, rel=0.01)       # Pappus: V = A ℓ, outward oriented
