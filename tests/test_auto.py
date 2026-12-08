"""Potatoes on their own: tempered class weights, the whole law, morph paths and the harvest."""

import json
import math

import numpy as np
import pytest

from conftest import sphere
from potato_launcher import PotatoParams
from potato_launcher.cli import main
from potato_launcher.harvest import lay_out, seeds
from potato_launcher.mesh import Mesh
from potato_launcher.morphospace import (MIXTURE, SHAPES, Shape, certify_shape, embed, embed_certified, interpolate,
                                   sample_mixture, tempered)
from potato_launcher.random_fields import gaussian_random_sphere, great_circle, isotropic_field

INF = math.inf


def entropy(p: dict) -> float:
    q = np.array(list(p.values()))
    return float(-(q * np.log(q)).sum())


# ---------------------------------------------------------------------------
# tempered class weights π^(1/T)
# ---------------------------------------------------------------------------

def test_temperature_one_is_the_mixture_and_infinity_is_uniform():
    total = sum(MIXTURE.values())
    assert tempered() == pytest.approx({k: v / total for k, v in MIXTURE.items() if v > 0})
    uniform = tempered(temperature=INF)
    assert set(uniform) == set(MIXTURE)
    assert all(v == pytest.approx(1.0 / len(MIXTURE)) for v in uniform.values())
    assert tempered(temperature=1e12) == pytest.approx(uniform)


def test_entropy_of_the_class_grows_with_the_temperature():
    H = [entropy(tempered(temperature=T)) for T in (0.25, 0.5, 1.0, 2.0, 4.0, 16.0, INF)]
    assert all(b > a for a, b in zip(H, H[1:]))
    assert H[-1] == pytest.approx(math.log(len(MIXTURE)))


def test_zero_weights_stay_out_and_temperature_must_be_positive():
    w = {"round": 0.0, "oblong": 1.0, "spiral": 3.0}
    assert list(tempered(w, 2.0)) == ["oblong", "spiral"]
    assert tempered(w, 2.0)["spiral"] == pytest.approx(math.sqrt(3) / (1 + math.sqrt(3)))
    for T in (0.0, -1.0):
        with pytest.raises(ValueError):
            tempered(w, T)
    rng = np.random.default_rng(0)
    assert {sample_mixture(rng, weights=w, temperature=INF)[0] for _ in range(40)} == {"oblong", "spiral"}


# ---------------------------------------------------------------------------
# PotatoParams.random: the whole law, nothing chosen by hand
# ---------------------------------------------------------------------------

def test_random_potato_is_deterministic_in_its_seed():
    assert PotatoParams.random(7) == PotatoParams.random(7)
    assert PotatoParams.random(7) != PotatoParams.random(8)
    p = PotatoParams.random(7, temperature=INF)
    assert p.seed == 7 and p.variation == 0.0                    # θ is drawn already: generate only projects
    q = PotatoParams.random(7, temperature=INF, detail=5, variety="sumi")
    assert (q.detail, q.variety) == (5, "sumi")
    assert Shape.from_params(q) == Shape.from_params(p)        # the skin and the level do not move θ
    with pytest.raises(KeyError):
        PotatoParams.random(7, variety="not-a-potato")


def test_at_infinite_temperature_the_stream_is_varied_and_every_theta_certified():
    ps = [PotatoParams.random(s, temperature=INF) for s in range(60)]
    assert len({p.shape_class for p in ps}) >= 14                # E = 17 (1 − (16/17)^60) ≈ 16.5
    assert len({p.variety for p in ps}) >= 5
    assert all(certify_shape(Shape.from_params(p)).certified for p in ps)


def test_at_temperature_one_the_classes_follow_the_mixture():
    from scipy.stats import chi2
    n = 600
    drawn = [PotatoParams.random(s).shape_class for s in range(n)]
    pi = tempered()
    x2 = sum((drawn.count(k) - n * p) ** 2 / (n * p) for k, p in pi.items())
    assert chi2.sf(x2, len(pi) - 1) > 1e-3                      # Pearson's test does not reject π


# ---------------------------------------------------------------------------
# the morph path: natural coordinates for θ, a great circle for G
# ---------------------------------------------------------------------------

def test_segment_ends_and_natural_coordinates():
    a = SHAPES["reniform"].replace(plane=0.1)
    b = SHAPES["spiral"].replace(plane=2 * math.pi - 0.1)
    assert interpolate(a, b, 0.0) == a
    e = interpolate(a, b, 1.0)
    assert e.replace(plane=b.plane) == b
    assert math.remainder(e.plane - b.plane, 2 * math.pi) == pytest.approx(0.0, abs=1e-12)
    m = interpolate(a, b, 0.5)
    assert m.length == pytest.approx(math.sqrt(a.length * b.length))          # log-linear
    assert m.width_ratio == pytest.approx(math.sqrt(a.width_ratio * b.width_ratio))
    assert m.bend == pytest.approx(0.5 * (a.bend + b.bend))                     # linear
    assert m.plane == pytest.approx(0.0, abs=1e-12)                             # the shorter arc, not through π
    assert interpolate(a, b, -1.0) == a and interpolate(a, b, 2.0) == e


def test_the_number_of_necks_switches_where_their_depth_is_zero():
    U, _ = sphere(5)
    a = SHAPES["concertina"]
    b = a.replace(necks=3, neck_depth=0.25, length=1.2 * a.length)
    assert interpolate(a, b, 0.25).necks == 2 and interpolate(a, b, 0.75).necks == 3
    assert interpolate(a, b, 0.5).neck_depth == 0.0
    X = [embed(U, interpolate(a, b, t)).X for t in np.linspace(0.0, 1.0, 65)]
    steps = np.array([np.abs(X[i + 1] - X[i]).max() for i in range(64)])
    assert steps.max() < 2.0 * np.median(steps)               # no step stands out, the switch included
    jump = np.abs(embed(U, interpolate(a, b, 0.5 - 1e-7)).X - embed(U, interpolate(a, b, 0.5 + 1e-7)).X).max()
    assert jump < 1e-4                                          # mm: the surface moves continuously


def test_great_circle_keeps_the_law_and_a_straight_line_does_not():
    U, _ = sphere(3)
    rng = np.random.default_rng(5)
    A = np.array([isotropic_field(U, rng) for _ in range(300)])
    B = np.array([isotropic_field(U, rng) for _ in range(300)])
    assert np.array_equal(great_circle(A[0], B[0], 0.0), A[0])
    assert great_circle(A[0], B[0], 1.0) == pytest.approx(B[0], abs=1e-12)
    t = 0.3
    g = great_circle(A, B, t)
    line = (1 - t) * A + t * B
    assert (A ** 2).mean() == pytest.approx(1.0, abs=0.1)       # the field has unit variance
    assert (g ** 2).mean() == pytest.approx((A ** 2).mean(), rel=0.08)
    assert (line ** 2).mean() == pytest.approx(((1 - t) ** 2 + t ** 2) * (A ** 2).mean(), rel=0.08)
    assert np.allclose(great_circle(A, B, 0.5), (A + B) * math.sqrt(0.5), atol=1e-14)   # at ½: √2 × the midpoint


def test_the_random_sphere_is_the_exponential_of_the_unit_field():
    U, _ = sphere(4)
    r = gaussian_random_sphere(U, np.random.default_rng(9), 0.07, lmax=6, spectral_index=4.0)
    s = isotropic_field(U, np.random.default_rng(9), lmax=6, spectral_index=4.0)
    assert np.allclose(r, np.exp(0.07 * s - 0.5 * 0.07 ** 2))


def test_every_frame_between_two_random_potatoes_is_certified():
    """The page's auto mode: θ along the segment, G along the great circle, each frame certified."""
    U, _ = sphere(5)
    rng = np.random.default_rng(2)
    sigma = 0.03
    for k in range(4):
        a, b = (Shape.from_params(PotatoParams.random(s, temperature=INF)) for s in (2 * k, 2 * k + 1))
        sa, sb = (isotropic_field(U, rng, lmin=3, lmax=6, spectral_index=4.0) for _ in range(2))
        for t in np.linspace(0.0, 1.0, 7):
            G = np.exp(sigma * great_circle(sa, sb, t) - 0.5 * sigma * sigma)
            e = embed_certified(U, interpolate(a, b, t), radial=G)
            assert e.certificate.certified


# ---------------------------------------------------------------------------
# the harvest
# ---------------------------------------------------------------------------

def test_harvest_seeds_are_a_stream():
    s = seeds(0, 12)
    assert s == seeds(0, 12) and seeds(0, 5) == s[:5]           # a harvest of n is the start of a larger one
    assert len(set(s)) == 12 and all(0 <= x < 2 ** 31 for x in s)
    assert not set(s) & set(seeds(1, 12))


def box(size, at):
    c = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], float)
    F = np.array([[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5], [0, 4, 5], [0, 5, 1],
                  [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])
    return Mesh(c * np.asarray(size, float) + np.asarray(at, float), F)


def test_lay_out_rests_every_tuber_on_the_table_without_overlap():
    rng = np.random.default_rng(4)
    meshes = [box(rng.uniform([40, 25, 15], [140, 70, 50]), rng.uniform(-50, 50, 3)) for _ in range(7)]
    out = lay_out(meshes, columns=3)
    assert len(out) == 7
    for m, o in zip(meshes, out):
        d = o.vertices - m.vertices
        assert np.allclose(d, d[0])                                 # a translation: the pose is kept
        assert o.vertices[:, 2].min() == pytest.approx(0.0, abs=1e-9)
    lo = np.array([o.vertices.min(0) for o in out])
    hi = np.array([o.vertices.max(0) for o in out])
    for i in range(7):
        for j in range(i):
            apart = (lo[i, :2] >= hi[j, :2]) | (lo[j, :2] >= hi[i, :2])
            assert apart.any()                                      # the boxes on the table are disjoint
    yc = 0.5 * (lo[:, 1] + hi[:, 1])
    assert yc[0] > yc[3] > yc[6]                                    # rows of three, the first is the farthest
    assert 0.5 * (lo[6, 0] + hi[6, 0]) == pytest.approx(0.0, abs=1e-9)   # a short last row is centred
    assert lay_out([]) == []


# ---------------------------------------------------------------------------
# the command line
# ---------------------------------------------------------------------------

def test_cli_harvest_and_random_generate(tmp_path):
    js, png = tmp_path / "h.json", tmp_path / "h.png"
    assert main(["harvest", "-n", "2", "--seed", "3", "--detail", "5", "--png", str(png), "--width", "320",
                 "--height", "180", "--json", str(js), "--quiet"]) == 0
    rows = json.loads(js.read_text())
    assert [r["seed"] for r in rows] == seeds(3, 2)
    assert all(r["certificate"]["certified"] and r["drawn"] in SHAPES for r in rows)
    assert png.stat().st_size > 1000

    one = tmp_path / "p.json"
    assert main(["generate", "--random", "--seed", str(rows[0]["seed"]), "--temperature", "inf", "--detail", "5",
                 "-o", str(tmp_path / "p.glb"), "--json", str(one), "--quiet"]) == 0
    p = json.loads(one.read_text())["params"]
    assert (p["shape_class"], p["variety"]) == (rows[0]["drawn"], rows[0]["variety"])   # grown again alone
    with pytest.raises(SystemExit):
        main(["generate", "--random", "--shape", "round", "--quiet"])
