"""End-to-end: every preset satisfies the theorems; exports are well formed."""

import json
import struct

import numpy as np
import pytest

from conftest import potato
from potato_launcher import VARIETIES, PotatoParams, generate
from potato_launcher.export import write_glb, write_ply, write_stl
from potato_launcher.viz import VIEWS


@pytest.mark.parametrize("variety", sorted(VARIETIES))
def test_invariants(variety):
    s = potato(variety).stats
    assert s["euler_characteristic"] == 2
    assert s["gauss_bonnet_error"] < 1e-8
    assert abs(s["holonomy_total"] - 4 * np.pi) < 1e-8
    assert s["poincare_hopf_sum"] == 2
    assert s["banchoff_sum"] == 2
    assert s["conformal_flipped_faces"] == 0
    assert s["qc_dilatation_mean"] < s["qc_naive_mean"]
    assert s["willmore_macro"] >= 1.0
    assert s["embedding_certified"]                         # the shape formula is an embedding
    assert s["delaunay_min_weight"] >= 0                     # discrete maximum principle
    assert s["relief_min_stretch"] >= 0.5 - 1e-9              # the relief offset is an immersion
    assert 0.5 < s["sphericity"] < 1.0
    assert s["volume_cm3"] > 0


def test_deterministic():
    a = generate(PotatoParams.preset("red", seed=9, detail=4, conformal_uv=False, analysis=False))
    b = generate(PotatoParams.preset("red", seed=9, detail=4, conformal_uv=False, analysis=False))
    assert np.array_equal(a.tuber.vertices, b.tuber.vertices)


def test_phyllotaxis_golden_angle():
    p = potato("russet")
    eyes = sorted([e for e in p.eyes if not e.is_apical], key=lambda e: e.node)
    psi = np.deg2rad(p.params.divergence_deg)
    d = np.angle(np.exp(1j * (np.diff([e.azimuth for e in eyes]) - psi)))
    assert np.degrees(np.abs(d)).max() < 30           # golden angle up to the 6° jitter
    t = [e.t for e in eyes]
    assert np.all(np.diff(t) > -0.05)                 # acropetal order


@pytest.mark.parametrize("shape", ["reniform", "concertina", "fusiform", "elongated"])
def test_the_shape_class_survives_the_pipeline(shape):
    """θ = the class mean (small spread), then GRS, RKHS warp, relief and eyes: still read back as the class."""
    s = potato("sumi", shape=shape, variation=0.3).stats
    assert s["embedding_certified"]
    assert s["shape_class"] == shape


def test_secondary_growth_fingers_and_knobs():
    s = potato("sumi", shape="digitate").stats
    assert s["fingers"] == 4 and s["shape_class"] == "digitate"
    assert s["growth_volume_cm3"] > 0                                   # Reynolds: the flows add volume
    s = potato("sumi", shape="tuberosed").stats
    assert s["knobs"] >= 5 and s["shape_class"] == "tuberosed"


def test_resting_pose_is_stable():
    """The centre of mass projects into the face the potato rests on."""
    p = potato("fingerling")
    X, F = p.tuber.vertices, p.tuber.faces
    a, b, c = X[F[:, 0]], X[F[:, 1]], X[F[:, 2]]
    vol = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
    com = (vol[:, None] * (a + b + c)).sum(0) / (4.0 * vol.sum())
    from scipy.spatial import ConvexHull
    support = X[X[:, 2] < 1e-9 * p.stats["length_mm"]]
    assert len(support) >= 3
    hull = ConvexHull(support[:, :2])
    eq = hull.equations
    assert np.all(eq[:, :2] @ com[:2] + eq[:, 2] <= 1e-9)


@pytest.mark.parametrize("name", ["morse", "umbilics", "conformal", "logmap"])
def test_views_and_their_index_sums(name):
    meshes, overlays, info = VIEWS[name](potato("red"))
    assert len(meshes) >= 1
    if "index_sum" in info:
        assert info["index_sum"] == pytest.approx(2.0)


def test_exports(tmp_path):
    p = potato("red")
    write_glb(tmp_path / "a.glb", p.meshes)
    d = (tmp_path / "a.glb").read_bytes()
    magic, version, total = struct.unpack("<4sII", d[:12])
    assert magic == b"glTF" and version == 2 and total == len(d)
    n = struct.unpack("<I", d[12:16])[0]
    doc = json.loads(d[20:20 + n])
    acc = doc["accessors"][doc["meshes"][0]["primitives"][0]["attributes"]["POSITION"]]
    assert acc["count"] == p.tuber.n_vertices
    write_stl(tmp_path / "a.stl", p.meshes)
    nf = sum(m.n_faces for m in p.meshes)
    assert (tmp_path / "a.stl").stat().st_size == 84 + 50 * nf
    write_ply(tmp_path / "a.ply", p.meshes)
    assert (tmp_path / "a.ply").read_bytes().startswith(b"ply\nformat binary_little_endian 1.0")
