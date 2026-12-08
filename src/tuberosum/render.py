"""A dependency-free software renderer (numpy only).

Vectorised triangle rasterisation with a z-buffer, a PCF shadow map for the
key light, per-vertex ambient occlusion estimated from depth maps rendered
along a Fibonacci lattice of directions, a ground plane with contact shadows,
ACES tone mapping and supersampling.  Good enough for README images and for
checking the geometry without a GPU.

Mathematical overlays are drawn per pixel: a scalar field is interpolated with
the barycentric coordinates of the visible triangle and its isolines are given
a constant width in screen space using finite differences of the image (the
software analogue of ``fwidth``).  Two fields give an anti-aliased
checkerboard, which is how conformality is made visible.
"""

from __future__ import annotations

import struct
import zlib
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from .mesh import Mesh, normalize, vertex_normals
from .skin import linear_to_srgb

__all__ = ["render", "write_png", "Camera", "Overlay"]


def write_png(path, img: np.ndarray) -> None:
    img = np.ascontiguousarray(img, dtype=np.uint8)
    h, w = img.shape[:2]
    ch = 4 if img.ndim == 3 and img.shape[2] == 4 else 3
    raw = b"".join(b"\x00" + img[y].tobytes() for y in range(h))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    color_type = 6 if ch == 4 else 2
    png = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, color_type, 0, 0, 0))
    png += chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b"")
    with open(path, "wb") as f:
        f.write(png)


@dataclass
class Camera:
    eye: np.ndarray
    target: np.ndarray
    up: np.ndarray
    fov_deg: float
    width: int
    height: int

    def basis(self):
        f = normalize(self.target - self.eye)
        r = normalize(np.cross(f, self.up))
        u = np.cross(r, f)
        return r, u, f

    def project(self, P: np.ndarray):
        r, u, f = self.basis()
        Q = P - self.eye
        xc, yc, zc = Q @ r, Q @ u, Q @ f
        foc = 0.5 * self.height / np.tan(np.deg2rad(self.fov_deg) / 2)
        zs = np.where(zc > 1e-6, zc, 1e-6)
        x = 0.5 * self.width + foc * xc / zs
        y = 0.5 * self.height - foc * yc / zs
        return np.stack([x, y], 1), zc

    def rays(self):
        r, u, f = self.basis()
        foc = 0.5 * self.height / np.tan(np.deg2rad(self.fov_deg) / 2)
        xs = (np.arange(self.width) + 0.5 - 0.5 * self.width) / foc
        ys = -(np.arange(self.height) + 0.5 - 0.5 * self.height) / foc
        X, Y = np.meshgrid(xs, ys)
        d = X[..., None] * r + Y[..., None] * u + f
        return normalize(d.reshape(-1, 3))


def rasterize(xy: np.ndarray, depth: np.ndarray, F: np.ndarray, W: int, H: int,
              keep: np.ndarray | None = None, chunk: int = 1_200_000):
    """Z-buffer rasterisation. Returns (triangle id, b0, b1, zbuf), all flat (H*W)."""
    zbuf = np.full(W * H, np.inf)
    tid = np.full(W * H, -1, dtype=np.int64)
    bb0 = np.zeros(W * H)
    bb1 = np.zeros(W * H)
    A, B, C = xy[F[:, 0]], xy[F[:, 1]], xy[F[:, 2]]
    za, zb, zc = depth[F[:, 0]], depth[F[:, 1]], depth[F[:, 2]]
    area = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
    xmin = np.minimum(np.minimum(A[:, 0], B[:, 0]), C[:, 0])
    xmax = np.maximum(np.maximum(A[:, 0], B[:, 0]), C[:, 0])
    ymin = np.minimum(np.minimum(A[:, 1], B[:, 1]), C[:, 1])
    ymax = np.maximum(np.maximum(A[:, 1], B[:, 1]), C[:, 1])
    x0 = np.clip(np.ceil(xmin - 0.5), 0, W - 1).astype(np.int64)
    x1 = np.clip(np.floor(xmax - 0.5), -1, W - 1).astype(np.int64)
    y0 = np.clip(np.ceil(ymin - 0.5), 0, H - 1).astype(np.int64)
    y1 = np.clip(np.floor(ymax - 0.5), -1, H - 1).astype(np.int64)
    valid = (np.abs(area) > 1e-12) & (x1 >= x0) & (y1 >= y0) & (np.minimum(np.minimum(za, zb), zc) > 0)
    valid &= (xmax >= 0) & (xmin <= W) & (ymax >= 0) & (ymin <= H)
    if keep is not None:
        valid &= keep
    size = np.maximum(x1 - x0 + 1, y1 - y0 + 1)
    k = 1
    while True:
        sel = valid & (size <= k) & (size > k // 2)
        idx = np.nonzero(sel)[0]
        if len(idx):
            ox = np.tile(np.arange(k), k)
            oy = np.repeat(np.arange(k), k)
            step = max(1, chunk // (k * k))
            for s0 in range(0, len(idx), step):
                ii = idx[s0:s0 + step]
                px = x0[ii, None] + ox[None, :]
                py = y0[ii, None] + oy[None, :]
                m = (px <= x1[ii, None]) & (py <= y1[ii, None])
                cx, cy = px + 0.5, py + 0.5
                a2 = area[ii, None]
                Ax, Ay, Bx, By, Cx, Cy = A[ii, 0, None], A[ii, 1, None], B[ii, 0, None], B[ii, 1, None], C[ii, 0, None], C[ii, 1, None]
                b0 = ((Cx - Bx) * (cy - By) - (Cy - By) * (cx - Bx)) / a2
                b1 = ((Ax - Cx) * (cy - Cy) - (Ay - Cy) * (cx - Cx)) / a2
                b2 = 1.0 - b0 - b1
                m &= (b0 >= -1e-6) & (b1 >= -1e-6) & (b2 >= -1e-6)
                if not m.any():
                    continue
                z = b0 * za[ii, None] + b1 * zb[ii, None] + b2 * zc[ii, None]
                pix = (py * W + px)[m]
                zf = z[m]
                tri = np.broadcast_to(ii[:, None], m.shape)[m]
                b0f, b1f = b0[m], b1[m]
                order = np.lexsort((zf, pix))
                ps = pix[order]
                first = np.ones(len(order), dtype=bool)
                first[1:] = ps[1:] != ps[:-1]
                w = order[first]
                pw, zw = pix[w], zf[w]
                better = zw < zbuf[pw]
                w, pw, zw = w[better], pw[better], zw[better]
                zbuf[pw] = zw
                tid[pw] = tri[w]
                bb0[pw] = b0f[w]
                bb1[pw] = b1f[w]
        if k >= max(W, H) * 2:
            break
        k *= 2
    return tid, bb0, bb1, zbuf


class _OrthoView:
    """Orthographic depth map looking along ``d`` (unit vector toward the scene)."""

    def __init__(self, d, center, radius, res, V, F):
        self.d = normalize(np.asarray(d, float))
        a = np.array([0.0, 0.0, 1.0]) if abs(self.d[2]) < 0.95 else np.array([1.0, 0.0, 0.0])
        self.r = normalize(np.cross(a, self.d))
        self.u = np.cross(self.d, self.r)
        self.c, self.R, self.res = center, radius, res
        xy, z = self.to_map(V)
        _, _, _, zb = rasterize(xy, z, F, res, res)
        self.z = zb.reshape(res, res)

    def to_map(self, P):
        Q = P - self.c
        x = (Q @ self.r + self.R) / (2 * self.R) * self.res
        y = (self.R - Q @ self.u) / (2 * self.R) * self.res
        z = Q @ self.d + 2 * self.R   # positive depth
        return np.stack([x, y], 1), z

    def visibility(self, P, bias, pcf=1):
        xy, z = self.to_map(P)
        ix = np.floor(xy[:, 0]).astype(int)
        iy = np.floor(xy[:, 1]).astype(int)
        acc = np.zeros(len(P))
        cnt = 0
        for dy in range(-pcf, pcf + 1):
            for dx in range(-pcf, pcf + 1):
                jx = np.clip(ix + dx, 0, self.res - 1)
                jy = np.clip(iy + dy, 0, self.res - 1)
                acc += (z - bias <= self.z[jy, jx]).astype(float)
                cnt += 1
        return acc / cnt


def _fibonacci_sphere(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    r = np.sqrt(1 - z * z)
    th = np.pi * (3 - np.sqrt(5)) * i
    return np.stack([r * np.cos(th), r * np.sin(th), z], 1)


def _fibonacci_hemisphere(n, zmin=0.04):
    i = np.arange(n) + 0.5
    z = zmin + (1 - zmin) * (1 - i / n)
    r = np.sqrt(1 - z * z)
    th = np.pi * (3 - np.sqrt(5)) * i
    return np.stack([r * np.cos(th), r * np.sin(th), z], 1)


def _cluster_proxy(V, F, cell):
    """Vertex-clustering simplification (Rossignac–Borrel): a cheap occluder for soft shadows."""
    key = np.floor((V - V.min(0)) / cell).astype(np.int64)
    _, inv = np.unique(key[:, 0] * 4_000_037 + key[:, 1] * 2_003 + key[:, 2], return_inverse=True)
    inv = inv.ravel()
    cnt = np.bincount(inv)
    P = np.stack([np.bincount(inv, V[:, k]) for k in range(3)], 1) / cnt[:, None]
    G = inv[F]
    ok = (G[:, 0] != G[:, 1]) & (G[:, 1] != G[:, 2]) & (G[:, 0] != G[:, 2])
    return P, G[ok]


@dataclass
class Overlay:
    """Per-pixel isolines of ``field`` (or a checkerboard of ``field`` × ``field2``) on ``meshes[mesh]``."""

    field: np.ndarray
    step: float
    color: tuple = (0.015, 0.015, 0.02)   # linear RGB of the ink
    width: float = 1.1                    # output pixels
    opacity: float = 0.9
    weight: np.ndarray | None = None      # per-vertex fade in [0, 1]
    period: float | None = None           # for angles: differences are wrapped
    mesh: int = 0
    field2: np.ndarray | None = None      # checkerboard mode
    step2: float | None = None
    period2: float | None = None
    contrast: float = 0.32


def _screen_gradient(g, period=None):
    """|∇g| in pixels from one-sided differences (the smaller one, so silhouettes do not bleed)."""
    def d(a, b):
        x = a - b
        if period is not None:
            x = (x + 0.5 * period) % period - 0.5 * period
        return np.abs(x)
    gx = np.full_like(g, np.nan)
    gx2 = np.full_like(g, np.nan)
    gx[:, :-1] = d(g[:, 1:], g[:, :-1])
    gx2[:, 1:] = gx[:, :-1]
    gy = np.full_like(g, np.nan)
    gy2 = np.full_like(g, np.nan)
    gy[:-1, :] = d(g[1:, :], g[:-1, :])
    gy2[1:, :] = gy[:-1, :]
    ax = np.nan_to_num(np.fmin(gx, gx2), nan=0.0)
    ay = np.nan_to_num(np.fmin(gy, gy2), nan=0.0)
    return np.hypot(ax, ay)


def _square_wave(f, step, grad):
    """Anti-aliased ±1 square wave with cells of width ``step``; 0 on the cell boundaries."""
    y = f / step
    k = np.floor(y)
    fr = y - k
    dpx = np.minimum(fr, 1 - fr) * step / np.maximum(grad, 1e-12)
    return (1 - 2 * (k % 2)) * np.clip(2 * dpx, 0, 1)


def _frame(V, view_dir, fov, W, H, fill):
    """Camera distance and target such that the projection of V fills ``fill`` of the frame."""
    P = V[:: max(1, len(V) // 30000)]
    lo, hi = V.min(0), V.max(0)
    target = 0.5 * (lo + hi)
    dist = 0.5 * np.linalg.norm(hi - lo) / np.sin(np.deg2rad(fov) / 2)
    up = np.array([0.0, 0.0, 1.0])
    foc = 0.5 * H / np.tan(np.deg2rad(fov) / 2)
    for _ in range(5):
        cam = Camera(target + view_dir * dist, target, up, fov, W, H)
        xy, _ = cam.project(P)
        x0, y0 = xy.min(0)
        x1, y1 = xy.max(0)
        r, u, _f = cam.basis()
        target = target + ((0.5 * (x0 + x1) - 0.5 * W) * r - (0.5 * (y0 + y1) - 0.5 * H) * u) * dist / foc
        dist *= max((x1 - x0) / (fill * W), (y1 - y0) / (fill * H))
    return Camera(target + view_dir * dist, target, up, fov, W, H)


def _aces(x):
    return np.clip((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14), 0, 1)


def _apply_overlay(ov: Overlay, alb, hit, t, w0, w1, w2, F, offsets, counts, W, H, ss):
    off, n = offsets[ov.mesh], counts[ov.mesh]
    i0, i1, i2 = F[t, 0], F[t, 1], F[t, 2]
    on = (i0 >= off) & (i0 < off + n)
    if not on.any():
        return alb

    def interp(f, per=None):
        f = np.asarray(f, dtype=float)
        a, b, c = f[i0[on] - off], f[i1[on] - off], f[i2[on] - off]
        if per is not None:                      # unwrap angles inside each triangle
            b = a + ((b - a + 0.5 * per) % per - 0.5 * per)
            c = a + ((c - a + 0.5 * per) % per - 0.5 * per)
        return w0[on] * a + w1[on] * b + w2[on] * c

    pix = np.nonzero(hit)[0][on]

    def image(v):
        g = np.full(W * H, np.nan)
        g[pix] = v
        return g.reshape(H, W)

    f1 = interp(ov.field, ov.period)
    g1 = _screen_gradient(image(f1), ov.period).ravel()[pix]
    wgt = np.ones(len(pix)) if ov.weight is None else np.clip(interp(ov.weight), 0, 1)
    wgt = np.nan_to_num(wgt)
    out = alb.copy()
    sub = out[on]
    if ov.field2 is None:
        fr = f1 / ov.step
        dpx = np.abs(fr - np.round(fr)) * ov.step / np.maximum(g1, 1e-12)
        a = ov.opacity * wgt * np.clip(0.5 * ov.width * ss + 0.5 - dpx, 0, 1)
        a = np.nan_to_num(a)
        sub = sub * (1 - a[:, None]) + np.asarray(ov.color)[None, :] * a[:, None]
    else:
        f2 = interp(ov.field2, ov.period2)
        g2 = _screen_gradient(image(f2), ov.period2).ravel()[pix]
        chk = _square_wave(f1, ov.step, g1) * _square_wave(f2, ov.step2 or ov.step, g2)
        chk = np.nan_to_num(chk) * wgt
        sub = sub * (1 + ov.contrast * chk)[:, None]
    out[on] = sub
    return out


def render(
    meshes: list[Mesh],
    width: int = 960,
    height: int = 720,
    supersample: int = 2,
    azimuth: float = -62.0,
    elevation: float = 28.0,
    fov: float = 28.0,
    fill: float = 0.70,
    ao_samples: int = 40,
    background=(0.93, 0.92, 0.90),
    ground=(0.84, 0.82, 0.78),
    exposure: float = 1.0,
    shade_mode: str = "color",
    overlays: tuple = (),
    ground_ao_samples: int = 72,
    frame_points: np.ndarray | None = None,
) -> np.ndarray:
    """Render coloured meshes resting on the plane z = 0; returns an sRGB uint8 image.

    ``fill`` is the fraction of the frame taken by the meshes; ``overlays`` is a
    sequence of :class:`Overlay` drawn per pixel on top of the vertex colours.
    ``frame_points`` frames (and lights) these points instead of the meshes:
    a fixed box keeps the camera still over the frames of an animation.
    """
    W, H = width * supersample, height * supersample
    Vs, Fs, Cs, Ns = [], [], [], []
    off = 0
    offsets = []
    for m in meshes:
        offsets.append(off)
        Vs.append(m.vertices)
        Fs.append(m.faces + off)
        Cs.append(m.colors if m.colors is not None else np.full((m.n_vertices, 3), 0.6))
        Ns.append(vertex_normals(m.vertices, m.faces))
        off += m.n_vertices
    V, F, Cv, Nv = np.concatenate(Vs), np.concatenate(Fs), np.concatenate(Cs), np.concatenate(Ns)

    Vf = V if frame_points is None else np.asarray(frame_points, dtype=float)
    lo, hi = Vf.min(0), Vf.max(0)
    center = 0.5 * (lo + hi)
    radius = 0.5 * np.linalg.norm(hi - lo)
    az, el = np.deg2rad(azimuth), np.deg2rad(elevation)
    view_dir = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    cam = _frame(Vf, view_dir, fov, W, H, fill)

    xy, z = cam.project(V)
    cen = V[F].mean(1)
    fn = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    front = np.einsum("ij,ij->i", fn, cam.eye - cen) > 0
    tid, b0, b1, _ = rasterize(xy, z, F, W, H, keep=front)

    # lighting setup
    key = normalize(np.array([-0.45, -0.75, 0.95]))
    fill = normalize(np.array([0.8, -0.2, 0.35]))
    scene_c = center.copy()
    scene_c[2] = 0.5 * hi[2]
    sh_R = radius * 2.6
    shadow = _OrthoView(-key, scene_c, sh_R, 2048, V, F)
    # ambient occlusion from depth maps along a Fibonacci lattice
    dirs = _fibonacci_sphere(ao_samples)
    ao_views = [_OrthoView(-d, scene_c, radius * 1.05, 320, V, F) for d in dirs if d[2] > -0.05]
    ao_dirs = np.array([d for d in dirs if d[2] > -0.05])
    eps = 0.004 * radius
    num = np.zeros(len(V))
    den = np.zeros(len(V))
    Pv = V + eps * Nv
    for d, view in zip(ao_dirs, ao_views):
        w = np.maximum(0, Nv @ d)
        vis = view.visibility(Pv, bias=0.006 * radius, pcf=0)
        num += w * vis
        den += w
    den_below = np.maximum(0, -Nv[:, 2]) * len(ao_dirs) * 0.5  # the table blocks the lower hemisphere
    ao_v = num / np.maximum(den + den_below, 1e-9)

    img = np.zeros((W * H, 3))
    hit = tid >= 0
    t = tid[hit]
    w0, w1 = b0[hit], b1[hit]
    w2 = 1 - w0 - w1
    i0, i1, i2 = F[t, 0], F[t, 1], F[t, 2]
    n = normalize(w0[:, None] * Nv[i0] + w1[:, None] * Nv[i1] + w2[:, None] * Nv[i2])
    p = w0[:, None] * V[i0] + w1[:, None] * V[i1] + w2[:, None] * V[i2]
    if shade_mode == "color":
        alb = w0[:, None] * Cv[i0] + w1[:, None] * Cv[i1] + w2[:, None] * Cv[i2]
    else:
        alb = np.full((len(t), 3), 0.55)
    for ov in overlays:
        alb = _apply_overlay(ov, alb, hit, t, w0, w1, w2, F, offsets, [m.n_vertices for m in meshes], W, H,
                             supersample)
    ao = w0 * ao_v[i0] + w1 * ao_v[i1] + w2 * ao_v[i2]
    vis_key = shadow.visibility(p + 0.003 * radius * n, bias=0.004 * radius, pcf=2)
    ndl = n @ key
    wrap = 0.08
    diff = np.clip((ndl + wrap) / (1 + wrap), 0, None)
    view = normalize(cam.eye - p)
    hvec = normalize(key[None, :] + view)
    spec = 0.045 * np.clip((n * hvec).sum(1), 0, None) ** 18
    sky = 0.55 * (0.6 + 0.4 * n[:, 2])
    bounce = 0.18 * np.clip(-n[:, 2], 0, None)
    rim = 0.20 * np.clip(1 - (n * view).sum(1), 0, 1) ** 3
    lightv = 2.3 * diff * vis_key + (sky + bounce) * ao + 0.35 * np.clip(n @ fill, 0, None) * (0.4 + 0.6 * ao)
    col = alb * lightv[:, None] * np.array([1.0, 0.98, 0.95]) + (spec * vis_key + rim * ao)[:, None] * np.array([1.0, 0.97, 0.92])
    img[hit] = col

    # ground plane z = 0 with shadow and contact occlusion
    miss = ~hit
    rays = cam.rays()[miss]
    tg = -cam.eye[2] / np.where(rays[:, 2] < -1e-9, rays[:, 2], -1e-9)
    G = cam.eye + tg[:, None] * rays
    gvis = shadow.visibility(G, bias=0.003 * radius, pcf=2)
    # ground occlusion: cosine-weighted visibility on a world-space grid, many directions,
    # against a vertex-clustered proxy, then blurred – the plane is flat, so this is exact up to blur
    Vp, Fp = _cluster_proxy(V, F, radius / 70.0)
    ng, ext = 180, 2.6 * radius
    gx = center[0] + np.linspace(-ext, ext, ng)
    gy = center[1] + np.linspace(-ext, ext, ng)
    GX, GY = np.meshgrid(gx, gy)
    Gg = np.stack([GX.ravel(), GY.ravel(), np.full(ng * ng, eps)], 1)
    gnum = np.zeros(ng * ng)
    gden = 0.0
    for d in _fibonacci_hemisphere(ground_ao_samples):
        view = _OrthoView(-d, scene_c, radius * 1.05, 256, Vp, Fp)
        gnum += d[2] * view.visibility(Gg, bias=0.01 * radius, pcf=1)
        gden += d[2]
    grid = gaussian_filter((gnum / gden).reshape(ng, ng), 1.2, mode="nearest")
    ix = (G[:, 0] - gx[0]) / (gx[1] - gx[0])
    iy = (G[:, 1] - gy[0]) / (gy[1] - gy[0])
    gao = map_coordinates(grid, [iy, ix], order=1, mode="constant", cval=1.0)
    gcol = np.asarray(ground)[None, :] ** 2.2 * (1.9 * np.clip(key[2], 0, 1) * gvis + 0.55 * gao)[:, None]
    rr = np.linalg.norm(G[:, :2] - center[:2], axis=1) / radius
    fade = np.clip((rr - 1.6) / 2.2, 0, 1)[:, None]
    bg = np.asarray(background) ** 2.2 * 1.75
    img[miss] = gcol * (1 - fade) + bg[None, :] * fade
    img[miss & (cam.rays()[:, 2] >= -1e-9)] = bg

    img = _aces(img * exposure * 0.62)
    img = linear_to_srgb(img).reshape(H, W, 3)
    if supersample > 1:
        img = img.reshape(height, supersample, width, supersample, 3).mean((1, 3))
    return (np.clip(img, 0, 1) * 255 + 0.5).astype(np.uint8)
