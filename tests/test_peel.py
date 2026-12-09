import numpy as np
import pytest
from conftest import potato, sphere

from potato_launcher.cli import main
from potato_launcher.dec import MeshOperators
from potato_launcher.mesh import edges_unique, vertex_normals
from potato_launcher.peel import (ball_shell_volume, peel, persistent_maxima, pole_angle, shell_volume,
                                  spiral_centerlines, strip, total_curvatures, turn_spacing, turning_per_turn)

R = 40.0


def _ball(level=5):
    U, F = sphere(level)
    return U, R * U, F


def test_steiner_is_exact_on_a_ball():
    U, X, F = _ball()
    A, M, K = total_curvatures(X, F)
    assert K == pytest.approx(4 * np.pi, abs=1e-9)               # Gauss–Bonnet, discrete and exact
    for h in (0.5, 2.0, 8.0):
        exact = 4 * np.pi / 3 * (R ** 3 - (R - h) ** 3)
        assert shell_volume(A, M, h, K) == pytest.approx(exact, rel=2e-3)
        assert ball_shell_volume(4 * np.pi / 3 * R ** 3, h) == pytest.approx(exact, rel=1e-12)


def test_steiner_matches_the_inner_parallel_surface(lumpy):
    V, F = lumpy
    A, M, K = total_curvatures(V, F)
    N = vertex_normals(V, F)
    vol = MeshOperators(V, F).volume()
    for h in (0.005, 0.02):
        direct = vol - MeshOperators(V - h * N, F).volume()
        assert shell_volume(A, M, h, K) == pytest.approx(direct, rel=0.01)
    # the h² term is the total mean curvature: without it the error is far larger
    h = 0.05
    direct = vol - MeshOperators(V - h * N, F).volume()
    assert abs(A * h - direct) > 5 * abs(shell_volume(A, M, h, K) - direct)


def _ball_spiral(w):
    U, X, F = _ball(6)
    start, end = int(np.argmax(U[:, 0])), int(np.argmin(U[:, 0]))
    d = R * np.arccos(np.clip(U @ U[start], -1, 1))
    psi = pole_angle(U, U[start], U[end])
    return U, X, F, d, spiral_centerlines(X, F, d, psi, w, poles=(start, end))


def test_spiral_on_a_ball_is_one_strip_of_constant_width():
    w = 10.0
    U, X, F, d, chains = _ball_spiral(w)
    assert len(chains) == 1 and not chains[0]["closed"]
    c = chains[0]
    A = 4 * np.pi * R ** 2
    assert c["length"] * w / A == pytest.approx(1.0, abs=0.01)  # the strip is A/w long
    assert np.all(np.diff(c["turn"]) > -1e-9)                   # d grows along the strip
    P, N, T, kg, flat, step = strip(c, U, w)
    gap = turn_spacing(P, T, w)
    chord = 2 * R * np.sin(w / (2 * R)) / w                     # turns are w apart along the sphere
    assert np.median(gap) == pytest.approx(chord, abs=0.01)
    assert np.percentile(gap, 95) - np.percentile(gap, 5) < 0.05


def test_flat_strip_turns_as_gauss_bonnet_says():
    # a turn around the cap of geodesic radius r turns by 2π − ∫_cap K = 2π cos(r/R)
    w = 10.0
    U, X, F, d, chains = _ball_spiral(w)
    P, N, T, kg, flat, step = strip(chains[0], U, w)
    ks, turning = turning_per_turn(kg, T, step)
    expected = 2 * np.pi * np.cos(w * (ks + 0.5) / R)
    assert np.abs(turning - expected).max() < 0.06 * 2 * np.pi
    # laid flat the strip keeps its length
    assert np.linalg.norm(np.diff(flat, axis=0), axis=1).sum() == pytest.approx(step * (len(flat) - 1), rel=1e-9)


def test_persistent_maxima_count_strips():
    U, F = sphere(5)
    E = edges_unique(F)
    v, p = persistent_maxima(U[:, 0], E)
    assert len(v) == 1 and np.isinf(p[0])
    a, b = np.array([1.0, 0, 0]), np.array([0, 1.0, 0])
    f = np.maximum(np.exp(-8 * ((U - a) ** 2).sum(1)), 0.6 * np.exp(-8 * ((U - b) ** 2).sum(1)))
    v, p = persistent_maxima(f, E)
    # the lower bump dies at the saddle between the two, where the tails meet (≈ e^{−4.9})
    assert len(v) == 2 and v[1] == np.argmax(U @ b) and p[1] == pytest.approx(0.6 - 0.007, abs=0.01)
    assert len(persistent_maxima(f, E, min_persistence=0.7)[0]) == 1


def test_peel_a_potato():
    pot = potato("russet", seed=1)
    pl = peel(pot, width=15.0, depth=1.0)
    assert pl.pieces == 1
    assert pl.length * pl.width / pl.area == pytest.approx(1.0, abs=0.03)
    assert pl.spacing[1] == pytest.approx(1.0, abs=0.03)
    assert 0.0 < pl.removed_fraction < 0.2
    assert pl.excess_over_ball > 0                               # the ball loses least (isoperimetry)
    assert pl.eyes_left == sum(e.depth > 1.0 for e in pot.eyes)
    gb = 1 - pl.cap_curvature / (2 * np.pi)
    assert np.abs(pl.turning / (2 * np.pi) - gb).max() < 0.15
    direct = pl.volume - MeshOperators(pl.vertices - pl.depth * vertex_normals(pl.vertices, pl.faces),
                                       pl.faces).volume()
    assert pl.removed == pytest.approx(direct, rel=0.01)


def test_cli_peel(tmp_path):
    png, svg = tmp_path / "peel.png", tmp_path / "peel.svg"
    assert main(["peel", "--seed", "1", "--detail", "5", "--width", "18", "--png", str(png), "--svg", str(svg),
                 "--quiet"]) == 0
    assert png.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    assert svg.read_text().startswith("<svg")
