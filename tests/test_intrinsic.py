"""Intrinsic Delaunay triangulations, signposts, local charts and admissible offsets."""

import numpy as np
import pytest
import scipy.sparse.linalg as spla

from conftest import sphere
from potato_launcher.connection import Connection, wrap_angle
from potato_launcher.dec import HeatGeodesics, MeshOperators
from potato_launcher.intrinsic import IntrinsicOperators, IntrinsicTriangulation, patch_log_map
from potato_launcher.mesh import face_normals, normalize, vertex_normals
from potato_launcher.shape import admissible_offset


def squeezed_sphere(level=5, squeeze=3.0):
    """The unit sphere, badly triangulated: icosphere points pushed toward the poles."""
    U, F = sphere(level)
    return normalize(U * np.array([1.0, 1.0, squeeze])), F


def negative_weights(ops):
    L = ops.L.tocoo()
    off = L.row != L.col
    return int((L.data[off] > 1e-12).sum() // 2)       # L_ij = −w_ij: a positive entry is a negative weight


def test_flips_reach_delaunay_and_keep_the_metric():
    X, F = squeezed_sphere(5)
    ext, io = MeshOperators(X, F), IntrinsicOperators(X, F)
    assert negative_weights(ext) > 1000 and io.flips > 1000
    assert negative_weights(io) == 0 and io.tri.non_delaunay == 0
    assert io.tri.edge_cotan_weights().min() >= 0
    # same piecewise-flat metric: cone angles and area are untouched by flips
    assert np.abs(io.angle_defect() - ext.angle_defect()).max() < 1e-10
    assert abs(io.total_area - ext.total_area) < 1e-12 * ext.total_area
    assert abs(io.angle_defect().sum() - 4 * np.pi) < 1e-10
    assert np.abs(io.L @ np.ones(io.n)).max() < 1e-10


def test_discrete_maximum_principle():
    """The heat kernel (M + tL)⁻¹δ is non-negative on the intrinsic Delaunay triangulation."""
    X, F = squeezed_sphere(5)
    src = int(np.argmax(X[:, 0]))
    u0 = np.zeros(len(X))
    u0[src] = 1.0
    kernels = []
    for ops in (MeshOperators(X, F), IntrinsicOperators(X, F)):
        t = ops.mean_edge_length ** 2
        kernels.append(spla.spsolve((ops.M + t * ops.L).tocsc(), u0))
    assert kernels[0].min() < -1e-3                     # obtuse triangles: negative heat
    assert kernels[1].min() >= -1e-15


def test_heat_method_on_a_bad_triangulation():
    X, F = squeezed_sphere(5)
    src = int(np.argmax(X[:, 0]))
    exact = np.arccos(np.clip(X @ X[src], -1, 1))
    sel = (exact > 0.2) & (exact < 2.6)
    err = [np.mean(np.abs(HeatGeodesics(ops).distance([src])[sel] - exact[sel]) / exact[sel])
           for ops in (MeshOperators(X, F), IntrinsicOperators(X, F))]
    assert err[0] > 0.2 and err[1] < 0.02


def test_signposts_follow_the_flips():
    """A flipped edge's signpost agrees with its chord direction on a smooth surface."""
    U, F = sphere(5)
    X = U * np.array([2.5, 1.0, 0.8])
    io = IntrinsicOperators(X, F)
    tri0 = IntrinsicTriangulation(X, F)
    N = vertex_normals(X, F)
    orig = set(zip(F.ravel().tolist(), F[:, [1, 2, 0]].ravel().tolist()))
    tail, head = io.tri.tail, io.F[:, [1, 2, 0]].ravel()
    new = [k for k in range(len(tail)) if (int(tail[k]), int(head[k])) not in orig]
    assert len(new) > 500
    err = np.array([abs(wrap_angle(tri0.chart_angle(X, int(tail[k]), X[head[k]] - X[tail[k]], N[tail[k]])
                                   - io.tri.signpost[k])) for k in new])
    assert np.median(err) < 0.01 and np.percentile(err, 95) < 0.05
    # surviving edges keep their signposts exactly
    key0 = tri0.tail * len(X) + F[:, [1, 2, 0]].ravel()
    key1 = tail * len(X) + head
    order = np.argsort(key0)
    pos = np.minimum(np.searchsorted(key0[order], key1), len(key0) - 1)
    keep = key0[order][pos] == key1
    assert np.abs(io.tri.signpost[keep] - tri0.signpost[order][pos][keep]).max() < 1e-12


def test_connection_on_intrinsic_triangulation_keeps_the_charts():
    """Vector heat flow on the iDT: Gauss–Bonnet for the holonomy and Poincaré–Hopf still exact."""
    X, F = squeezed_sphere(4)
    conn = Connection(IntrinsicOperators(X, F))
    assert abs(conn.face_holonomy().sum() - 4 * np.pi) < 1e-9
    z = conn.transport(0, 0.0)
    assert conn.face_indices(z).sum() == 2


def test_patch_log_map_on_sphere():
    U, F = sphere(5)
    tri = IntrinsicTriangulation(U, F)
    p_dir = normalize(np.array([0.3, 0.2, 1.0]))
    src = int(np.argmax(U @ p_dir))
    p = U[src]
    faces = np.nonzero(np.arccos(np.clip(U[F] @ p, -1, 1)).max(1) < 0.9)[0]
    ex = np.array([1.0, 0.0, 0.0])
    ref = tri.chart_angle(U, src, ex, vertex_normals(U, F)[src])
    vid, lg, d = patch_log_map(tri, faces, src, ref)
    th = np.arccos(np.clip(U[vid] @ p, -1, 1))
    e = normalize(ex - (ex @ p) * p)
    f = np.cross(p, e)
    dirv = U[vid] - (U[vid] @ p)[:, None] * p
    phi = np.arctan2(dirv @ f, dirv @ e)
    m = (th > 0.08) & (th < 0.55)
    ang = np.abs(wrap_angle(np.angle(lg[m]) - phi[m]))
    assert np.degrees(np.median(ang)) < 2.5 and np.degrees(np.percentile(ang, 95)) < 8.0
    assert np.mean(np.abs(np.abs(lg[m]) - th[m]) / th[m]) < 0.03
    assert np.mean(np.abs(d[m] - th[m]) / th[m]) < 0.03


def test_patch_boundary_is_never_flipped():
    X, F = squeezed_sphere(4)
    parent = IntrinsicTriangulation(X, F)
    faces = np.nonzero(X[F][:, :, 0].min(1) > 0.2)[0]
    tri, vid = IntrinsicTriangulation.patch(parent, faces)
    bnd0 = np.sort(np.stack([tri.tail[tri.twin < 0], tri.tail[3 * (np.nonzero(tri.twin < 0)[0] // 3)
                                                              + (np.nonzero(tri.twin < 0)[0] % 3 + 1) % 3]], 1), 1)
    tri.flip_to_delaunay()
    h = np.nonzero(tri.twin < 0)[0]
    bnd1 = np.sort(np.stack([tri.tail[h], tri.tail[3 * (h // 3) + (h % 3 + 1) % 3]], 1), 1)
    assert tri.flips > 0 and tri.non_delaunay == 0
    assert sorted(map(tuple, bnd0)) == sorted(map(tuple, bnd1))


@pytest.mark.parametrize("theta", [0.3, 0.5, 0.8])
def test_admissible_offset_never_crosses_the_focal_surface(theta):
    R = 2.0
    h = np.linspace(-3 * R, 3 * R, 601)
    k = np.full_like(h, 1.0 / R)
    safe = admissible_offset(h, k, k, theta)
    assert (1 + safe / R >= 1 - theta - 1e-12).all()       # convex: inward offsets are limited
    assert np.allclose(safe[h > 0], h[h > 0])              # … outward ones are not
    small = np.abs(h) < 1e-3 * R
    assert np.allclose(safe[small], h[small], rtol=1e-5, atol=0)


def test_saturated_offset_of_a_sphere_keeps_orientation():
    U, F = sphere(4)
    N = vertex_normals(U, F)
    rng = np.random.default_rng(3)
    h = -1.4 + 0.3 * rng.standard_normal(len(U))            # deeper than the radius, unevenly
    naive = U + h[:, None] * N
    safe = U + admissible_offset(h, np.ones(len(U)), np.ones(len(U)))[:, None] * N
    assert MeshOperators(naive, F).volume() < 0               # through the focal point: inside out
    assert MeshOperators(safe, F).volume() > 0
    out = np.einsum("ij,ij->i", face_normals(safe, F), normalize(safe[F].mean(1)))
    assert (out > 0).all()                                    # every face still faces outward
