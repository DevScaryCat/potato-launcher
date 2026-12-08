"""Writers: glTF binary (GLB), PLY, OBJ and STL.  No third-party dependencies.

glTF is Y-up and in metres; the model is Z-up and in millimetres, so GLB
export maps (x, y, z) mm → (x, z, −y) m.  PLY/OBJ/STL stay in millimetres.
"""

from __future__ import annotations

import json
import struct
import zlib

import numpy as np

from .mesh import Mesh, vertex_normals
from .skin import linear_to_srgb

__all__ = ["write_glb", "write_ply", "write_obj", "write_stl", "encode_png"]


def encode_png(img: np.ndarray) -> bytes:
    img = np.ascontiguousarray(img, dtype=np.uint8)
    h, w = img.shape[:2]
    ch = img.shape[2] if img.ndim == 3 else 1
    raw = b"".join(b"\x00" + img[y].tobytes() for y in range(h))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    color_type = {1: 0, 3: 2, 4: 6}[ch]
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, color_type, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def _to_gltf_space(P: np.ndarray, scale: float) -> np.ndarray:
    return np.stack([P[:, 0], P[:, 2], -P[:, 1]], 1) * scale


class _GLB:
    def __init__(self):
        self.doc = {
            "asset": {"version": "2.0", "generator": "potato-launcher"},
            "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [], "materials": [],
            "accessors": [], "bufferViews": [], "buffers": [],
        }
        self.bin = bytearray()

    def view(self, data: bytes, target: int | None = None) -> int:
        while len(self.bin) % 4:
            self.bin.append(0)
        bv = {"buffer": 0, "byteOffset": len(self.bin), "byteLength": len(data)}
        if target:
            bv["target"] = target
        self.bin.extend(data)
        self.doc["bufferViews"].append(bv)
        return len(self.doc["bufferViews"]) - 1

    def accessor(self, arr: np.ndarray, ctype: int, typ: str, normalized=False, minmax=False, target=34962) -> int:
        bv = self.view(arr.tobytes(), target)
        acc = {"bufferView": bv, "componentType": ctype, "count": int(arr.shape[0]), "type": typ}
        if normalized:
            acc["normalized"] = True
        if minmax:
            acc["min"] = [float(x) for x in arr.min(0)]
            acc["max"] = [float(x) for x in arr.max(0)]
        self.doc["accessors"].append(acc)
        return len(self.doc["accessors"]) - 1

    def finish(self) -> bytes:
        self.doc["buffers"] = [{"byteLength": len(self.bin)}]
        js = json.dumps(self.doc, separators=(",", ":")).encode()
        js += b" " * ((4 - len(js) % 4) % 4)
        while len(self.bin) % 4:
            self.bin.append(0)
        total = 12 + 8 + len(js) + 8 + len(self.bin)
        return (struct.pack("<4sII", b"glTF", 2, total) + struct.pack("<I4s", len(js), b"JSON") + js
                + struct.pack("<I4s", len(self.bin), b"BIN\x00") + bytes(self.bin))


def write_glb(
    path,
    meshes: list[Mesh],
    uv: tuple | None = None,
    texture: bytes | None = None,
    texture_mime: str = "image/png",
    scale: float = 0.001,
) -> None:
    """Write meshes to GLB.

    ``uv`` = (src, UV, F2) for the first mesh (the tuber), as returned by
    :func:`potato_launcher.conformal.spherical_uv`.  With ``texture`` (PNG/JPEG
    bytes) the tuber material samples it and vertex colours are omitted.
    """
    g = _GLB()
    mats = {}

    def material(kind: str, textured: bool) -> int:
        key = (kind, textured)
        if key not in mats:
            pbr = {"baseColorFactor": [1, 1, 1, 1], "metallicFactor": 0.0,
                   "roughnessFactor": 0.78 if kind == "skin" else 0.55}
            if textured:
                pbr["baseColorTexture"] = {"index": 0}
            g.doc["materials"].append({"name": kind, "pbrMetallicRoughness": pbr, "doubleSided": False})
            mats[key] = len(g.doc["materials"]) - 1
        return mats[key]

    if texture is not None:
        bv = g.view(texture)
        g.doc["images"] = [{"bufferView": bv, "mimeType": texture_mime}]
        g.doc["samplers"] = [{"magFilter": 9729, "minFilter": 9987, "wrapS": 10497, "wrapT": 33071}]
        g.doc["textures"] = [{"sampler": 0, "source": 0}]

    for k, m in enumerate(meshes):
        N = vertex_normals(m.vertices, m.faces)
        V, F, C = m.vertices, m.faces, m.colors
        tex = None
        if k == 0 and uv is not None:
            src, UV, F2 = uv
            V, N, F = V[src], N[src], F2
            C = C[src] if C is not None else None
            tex = UV
        attrs = {
            "POSITION": g.accessor(_to_gltf_space(V, scale).astype(np.float32), 5126, "VEC3", minmax=True),
            "NORMAL": g.accessor(_to_gltf_space(N, 1.0).astype(np.float32), 5126, "VEC3"),
        }
        textured = tex is not None and texture is not None
        if tex is not None:
            attrs["TEXCOORD_0"] = g.accessor(tex.astype(np.float32), 5126, "VEC2")
        if C is not None and not textured:
            c16 = np.concatenate([np.clip(C, 0, 1), np.ones((len(C), 1))], 1)
            attrs["COLOR_0"] = g.accessor((c16 * 65535 + 0.5).astype(np.uint16), 5123, "VEC4", normalized=True)
        idx = g.accessor(F.astype(np.uint32).ravel(), 5125, "SCALAR", target=34963)
        g.doc["meshes"].append({"name": m.name, "primitives": [
            {"attributes": attrs, "indices": idx, "material": material(m.material, textured)}]})
        g.doc["nodes"].append({"name": m.name, "mesh": len(g.doc["meshes"]) - 1})
        g.doc["scenes"][0]["nodes"].append(len(g.doc["nodes"]) - 1)
    with open(path, "wb") as f:
        f.write(g.finish())


def _merged(meshes: list[Mesh]):
    Vs, Fs, Cs, Ns = [], [], [], []
    off = 0
    for m in meshes:
        Vs.append(m.vertices)
        Fs.append(m.faces + off)
        Ns.append(vertex_normals(m.vertices, m.faces))
        Cs.append(m.colors if m.colors is not None else np.full((m.n_vertices, 3), 0.6))
        off += m.n_vertices
    return np.concatenate(Vs), np.concatenate(Fs), np.concatenate(Cs), np.concatenate(Ns)


def write_ply(path, meshes: list[Mesh]) -> None:
    V, F, C, N = _merged(meshes)
    c8 = (linear_to_srgb(C) * 255 + 0.5).astype(np.uint8)
    header = (
        "ply\nformat binary_little_endian 1.0\ncomment potato-launcher potato (mm)\n"
        f"element vertex {len(V)}\nproperty float x\nproperty float y\nproperty float z\n"
        "property float nx\nproperty float ny\nproperty float nz\n"
        "property uchar red\nproperty uchar green\nproperty uchar blue\n"
        f"element face {len(F)}\nproperty list uchar int vertex_indices\nend_header\n"
    ).encode()
    vdt = np.dtype([("p", "<f4", 3), ("n", "<f4", 3), ("c", "u1", 3)])
    va = np.empty(len(V), dtype=vdt)
    va["p"], va["n"], va["c"] = V, N, c8
    fdt = np.dtype([("k", "u1"), ("i", "<i4", 3)])
    fa = np.empty(len(F), dtype=fdt)
    fa["k"], fa["i"] = 3, F
    with open(path, "wb") as f:
        f.write(header)
        f.write(va.tobytes())
        f.write(fa.tobytes())


def write_obj(path, meshes: list[Mesh]) -> None:
    V, F, C, N = _merged(meshes)
    c = linear_to_srgb(C)
    with open(path, "w") as f:
        f.write("# potato-launcher potato (mm), vertex colours in sRGB\n")
        np.savetxt(f, np.concatenate([V, c], 1), fmt="v %.4f %.4f %.4f %.4f %.4f %.4f")
        np.savetxt(f, N, fmt="vn %.5f %.5f %.5f")
        F1 = F + 1
        np.savetxt(f, np.repeat(F1, 2, axis=1), fmt="f %d//%d %d//%d %d//%d")


def write_stl(path, meshes: list[Mesh]) -> None:
    V, F, _, _ = _merged(meshes)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    n = np.cross(b - a, c - a)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
    dt = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
    arr = np.zeros(len(F), dtype=dt)
    arr["n"] = n
    arr["v"] = np.stack([a, b, c], 1)
    with open(path, "wb") as f:
        f.write(b"potato-launcher potato (mm)".ljust(80, b" "))
        f.write(struct.pack("<I", len(F)))
        f.write(arr.tobytes())
