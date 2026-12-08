"""Web-ready assets: coarse geometry, fine detail baked over the conformal chart.

The tuber is exported at a coarse level of the icosphere hierarchy (level 6:
40,962 vertices) and the colours and normals of the full-resolution surface
are baked into equirectangular textures over the uniformising map.  Because
that map is conformal, texels stay square on the tuber (only their size
varies, by the conformal factor) and nothing tears or shears.

The normal map is in *object space* (glTF axes), for three.js's
``ObjectSpaceNormalMap``; it is written as a separate image.
"""

from __future__ import annotations

import numpy as np

from .conformal import bake_texture, spherical_uv
from .export import _to_gltf_space, write_glb
from .mesh import Mesh, normalize, vertex_normals
from .skin import linear_to_srgb

__all__ = ["potato_uv", "bake_web_textures", "write_web_glb", "web_json"]


def potato_uv(pot, n_vertices: int | None = None, faces: np.ndarray | None = None):
    """Seam-split equirectangular UVs of the conformal map; north pole = apical bud."""
    if pot.uv is None:
        return None
    S = normalize(pot.uv)
    north = S[pot.eyes[0].vertex]
    east = S[int(np.argmax(pot.tuber.vertices[:, 1]))]
    if n_vertices is None:
        return spherical_uv(S, pot.tuber.faces, north, east)
    return spherical_uv(S[:n_vertices], faces, north, east)


def bake_web_textures(pot, width: int = 2048):
    """(base colour, object-space normal map) as uint8 RGB images of size width × width/2."""
    src, UV, F2 = potato_uv(pot)
    X, F = pot.tuber.vertices, pot.tuber.faces
    base = bake_texture(UV, F2, pot.tuber.colors[src], width, width // 2)
    base8 = (np.clip(linear_to_srgb(np.clip(base, 0, 1)), 0, 1) * 255 + 0.5).astype(np.uint8)
    Ng = _to_gltf_space(vertex_normals(X, F), 1.0)
    nmap = bake_texture(UV, F2, 0.5 * (Ng[src] + 1.0), width, width // 2)
    nmap8 = (np.clip(nmap, 0, 1) * 255 + 0.5).astype(np.uint8)
    return base8, nmap8


def write_web_glb(pot, path, texture: bytes | None = None, texture_mime: str = "image/jpeg", level: int | None = None):
    """GLB with the tuber at a coarse ``level`` (default: level 6), conformal UVs and an optional texture."""
    ex = pot.tuber.extras
    H = ex["hierarchy"]
    lv = ex["levels"][1] if level is None else int(level)
    n, F = H.counts[lv], H.faces[lv]
    t = pot.tuber
    coarse = Mesh(t.vertices[:n], F, t.colors[:n], name="tuber", material="skin")
    write_glb(path, [coarse], uv=potato_uv(pot, n, F), texture=texture, texture_mime=texture_mime)


def _q16(a: np.ndarray, lo: float, hi: float) -> list[int]:
    return np.round((np.asarray(a) - lo) / (hi - lo) * 65535).astype(int).ravel().tolist()


def web_json(pot, level: int | None = None) -> dict:
    """Compact, text-only geometry for a browser viewer (glTF axes, millimetres).

    Positions and texture coordinates are 16-bit quantised integers; the
    tuber carries conformal UVs (u ∈ [0, 2) because of the seam split).
    Normals come from the object-space normal map.
    """
    ex = pot.tuber.extras
    H = ex["hierarchy"]
    lv = ex["levels"][1] if level is None else int(level)
    n, F = H.counts[lv], H.faces[lv]
    src, UV, F2 = potato_uv(pot, n, F)
    P = _to_gltf_space(pot.tuber.vertices[:n][src], 1.0)
    lo, hi = P.min(0), P.max(0)
    span = float((hi - lo).max())
    out = {
        "lo": [round(float(x), 4) for x in lo], "span": round(span, 5),
        "tuber": {"p": _q16(P - lo, 0, span), "uv": np.round(UV * [32767.5, 65535]).astype(int).ravel().tolist(),
                  "i": F2.astype(int).ravel().tolist()},
    }
    return out
