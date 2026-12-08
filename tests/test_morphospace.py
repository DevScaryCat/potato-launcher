"""The shape formula: its axis, its embedding theorem, the law of a cultivar and the CIP classes."""

import numpy as np
import pytest

from conftest import sphere
from potato_launcher.dec import MeshOperators
from potato_launcher.mesh import winding_number
from potato_launcher.morphospace import (GENERAL, SHAPES, UNUSUAL, Shape, axis, certify_shape, classify, descriptors,
                                   embed, embed_certified, outline, project, sample)
from potato_launcher.random_fields import gaussian_random_sphere


def test_circle_from_its_natural_equation():
    sh = Shape(length=100.0, bend=1.0)
    ax = axis(sh)
    R = 100.0 / 1.0
    assert np.linalg.norm(ax.P[-1] - ax.P[0]) == pytest.approx(2 * R * np.sin(0.5), rel=1e-10)
    centre = ax.P[len(ax.P) // 2] + R * ax.N1[len(ax.P) // 2]          # T' = κ N₁: the centre is on the N₁ side
    assert np.abs(np.linalg.norm(ax.P - centre, axis=1) - R).max() < 1e-8
    assert ax.total_curvature == pytest.approx(1.0)


def test_bishop_frame_is_orthonormal_and_parallel():
    ax = axis(Shape(length=120.0, bend=1.4, sickle=0.6, coil=2.5))
    Fr = np.stack([ax.T, ax.N1, ax.N2], 2)
    assert np.abs(np.einsum("nij,nik->njk", Fr, Fr) - np.eye(3)).max() < 1e-12
    dN1 = np.diff(ax.N1, axis=0)                                        # N₁' = −k₁ T: no N₂ component
    N2m = 0.5 * (ax.N2[1:] + ax.N2[:-1])
    assert np.abs(np.einsum("ij,ij->i", dN1, N2m)).max() < 1e-7
    assert np.linalg.norm(np.diff(ax.P, axis=0), axis=1).sum() == pytest.approx(120.0, rel=1e-6)


def test_lancret_constant_curvature_and_torsion_is_a_helix():
    """κ and τ = ω/L constant: the Darboux vector τT + κB is constant (Lancret)."""
    L, beta, omega = 100.0, 2.0, 3.0
    ax = axis(Shape(length=L, bend=beta, coil=omega))
    kap, tau = beta / L, omega / L
    Nf = (ax.k1[:, None] * ax.N1 + ax.k2[:, None] * ax.N2) / kap       # Frenet normal from the Bishop curvatures
    D = tau * ax.T + kap * np.cross(ax.T, Nf)
    assert np.abs(D - D[0]).max() < 1e-5 * np.linalg.norm(D[0])           # second-order integrator
    radius = kap / (kap ** 2 + tau ** 2)
    a = D[0] / np.linalg.norm(D[0])
    c = ax.P - np.outer(ax.P @ a, a)                                    # project to the plane ⟂ helix axis
    centre = c[0] + radius * Nf[0]
    assert np.abs(np.linalg.norm(c - centre, axis=1) - radius).max() < 1e-6 * L


@pytest.mark.parametrize("name", ["round", "oblong", "concertina", "clavate"])
def test_width_and_length_are_exact(name):
    U, _ = sphere(6)
    sh = SHAPES[name]
    e = embed(U, sh)
    assert 2 * e.rho.max() == pytest.approx(sh.width_ratio * sh.length, rel=3e-3)
    x = np.linspace(-1, 1, 4001)
    assert outline(x, sh).max() == pytest.approx(1.0)


@pytest.mark.parametrize("name", list(SHAPES))
def test_every_cip_shape_is_certified_and_embedded(name):
    U, F = sphere(4)
    e = embed(U, SHAPES[name])
    assert e.certificate.certified and e.certificate.max_kr < 1
    ops = MeshOperators(e.X, F)
    assert ops.volume() > 0
    lo, hi = e.X.min(0), e.X.max(0)
    Q = np.random.default_rng(0).uniform(lo, hi, (400, 3))
    w = winding_number(e.X, F, Q)
    assert np.all((np.abs(w) < 1e-6) | (np.abs(w - 1) < 1e-6))          # inside 1, outside 0: no overlap


def test_the_certificate_catches_a_self_intersection():
    U, F = sphere(4)
    sh = Shape(length=100.0, width_ratio=0.25, flatness=1.0, bluntness=4.0, bend=7.0)   # wraps past 2π
    e = embed(U, sh)
    assert e.certificate.max_kr < 1                                     # an immersion …
    assert not e.certificate.certified                                  # … that the theorem does not certify
    Q = np.random.default_rng(1).uniform(e.X.min(0), e.X.max(0), (3000, 3))
    assert np.abs(winding_number(e.X, F, Q)).max() > 1.5                # and indeed it overlaps itself


def test_closed_form_corollary():
    for beta, sigma, w in [(0.5, 0.3, 0.6), (1.2, 0.3, 0.4), (0.2, 1.3, 0.3), (1.4, 0.4, 0.5), (0.6, 0.9, 0.9)]:
        c = certify_shape(Shape(length=100.0, width_ratio=w, bend=beta, sickle=sigma))
        expected = beta + sigma <= np.pi / 2 and (beta + 2 * sigma) * w / 2 < 1
        assert c.corollary == expected
        if expected:
            assert c.certified


def test_projection_straightens_only_as_much_as_needed():
    bad = Shape(length=100.0, width_ratio=0.5, bend=5.0)
    good = project(bad)
    assert 0 < good.bend < 5.0 and certify_shape(good).certified
    assert not certify_shape(good.replace(bend=min(5.0, good.bend * 1.05))).certified
    ok = SHAPES["reniform"]
    assert project(ok) == ok


def test_law_is_deterministic_and_admissible():
    for name in ("spiral", "falcate", "reniform", "concertina"):
        mean = SHAPES[name]
        a = [sample(mean, np.random.default_rng(k), 1.0, margin=1.15) for k in range(12)]
        b = [sample(mean, np.random.default_rng(k), 1.0, margin=1.15) for k in range(12)]
        assert a == b
        assert all(certify_shape(s, margin=1.15).certified for s in a)
        assert len({round(s.length, 6) for s in a}) == len(a)            # individuals differ
    assert sample(SHAPES["oblong"], np.random.default_rng(0), 0.0) == SHAPES["oblong"]


@pytest.mark.parametrize("name", GENERAL + UNUSUAL)
def test_cip_classes_are_read_back(name):
    """The descriptors see the class in the surface alone (secondary growth is counted, not seen)."""
    U, _ = sphere(5)
    sh = SHAPES[name]
    e = embed(U, sh)
    d = descriptors(e.X, e.x)
    assert classify(d, knobs=8 if sh.knobbiness >= 1 else 0, fingers=sh.fingers) == name


@pytest.mark.parametrize("beta", [0.3, 0.9, 1.5, 2.5])
def test_bend_is_read_by_the_inscribed_angle(beta):
    """On a circular axis the half-chords A→B, B→C turn by half the arc AC wherever B lies: bend = β."""
    U, _ = sphere(5)
    e = embed(U, Shape(length=100.0, width_ratio=0.4, bend=beta))
    assert descriptors(e.X, e.x)["bend"] == pytest.approx(beta, rel=2e-3)


@pytest.mark.parametrize("name", ["compressed", "round", "oblong", "reniform"])
def test_axis_length_is_not_inflated_by_the_random_sphere(name):
    """A polyline through noisy ring centroids is longer than the axis; the station polyline is not."""
    U, _ = sphere(5)
    rng = np.random.default_rng(3)
    sh = SHAPES[name]
    for _ in range(4):
        e = embed(U, sh, radial=gaussian_random_sphere(U, rng, 0.06, lmax=6, spectral_index=4.0))
        assert descriptors(e.X, e.x)["axis_length_mm"] == pytest.approx(sh.length, rel=0.06)


def test_the_surface_itself_is_certified_whatever_the_random_sphere():
    """θ on the boundary of Θ leaves no room for G; embed_certified straightens the axis just enough."""
    U, _ = sphere(5)
    rng = np.random.default_rng(11)
    sh = project(SHAPES["spiral"].replace(bend=6.0), margin=1.0)
    failed = 0
    for _ in range(3):
        G = gaussian_random_sphere(U, rng, 0.12, lmax=6, spectral_index=4.0)
        raw, e = embed(U, sh, radial=G), embed_certified(U, sh, radial=G)
        failed += not raw.certificate.certified
        assert e.certificate.certified
        assert e.shape.bend <= sh.bend and e.shape.coil == sh.coil and e.shape.length == sh.length
        if raw.certificate.certified:
            assert e.shape == sh
    assert failed >= 1
