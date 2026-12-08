"""Build the gallery: photographs, mathematical views and web-ready GLBs.

    python examples/gallery.py [out/gallery [key ...]]

Writes, for every entry of ``GALLERY``: ``<key>.png`` (render),
``<key>.glb`` (level-6 tuber, conformal UVs, baked base colour),
``<key>_normal.png`` (object-space normal map baked from level 7),
``<key>.json`` (text-only quantised geometry for the web page) and the
requested mathematical views ``<key>_<view>.png``; plus ``<key>_meta.json``
(parameters, invariants, view statistics), merged into ``gallery.json``.
Existing images are kept, so naming keys re-runs only those entries (delete
an entry's images to redraw them).  On macOS, ``sips`` also writes JPEG
copies for the web page.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

from potato_launcher import PotatoParams, generate
from potato_launcher.cli import _jsonable, report
from potato_launcher.export import encode_png
from potato_launcher.render import render, write_png
from potato_launcher.viz import VIEWS
from potato_launcher.web import bake_web_textures, web_json, write_web_glb

ALL = list(VIEWS)
GALLERY = [
    # key, variety, seed, overrides, views
    ("russet", "russet", 7, dict(), ALL),
    ("yukon_gold", "yukon_gold", 2, dict(), ["umbilics", "conformal"]),
    ("red", "red", 3, dict(), ["logmap", "morse"]),
    ("purple", "purple", 4, dict(), ["phyllotaxis"]),
    ("fingerling", "fingerling", 5, dict(), ["conformal", "gauss"]),
    ("sumi", "sumi", 11, dict(), ["geodesic"]),
]

STAT_KEYS = ["length_mm", "width_mm", "thickness_mm", "volume_cm3", "mass_g", "surface_area_cm2", "sphericity",
             "willmore_macro", "gauss_bonnet_total_curvature", "gauss_bonnet_error", "euler_characteristic",
             "holonomy_total", "poincare_hopf_sum", "poincare_hopf_singularities", "banchoff_extrema",
             "banchoff_saddles", "banchoff_sum", "qc_dilatation_mean", "qc_naive_mean", "conformal_flipped_faces",
             "eyes", "knobs", "fingers", "growth_volume_cm3", "vertices", "faces",
             "negative_weight_edges_lv6", "delaunay_flips_lv6", "delaunay_min_weight",
             "relief_min_stretch", "relief_saturation_max_mm", "shape_class", "aspect",
             "embedding_max_kr", "embedding_total_curvature", "embedding_corollary", "embedding_certified"]


def to_jpeg(png: Path, quality: int = 88) -> Path | None:
    if shutil.which("sips") is None:
        return None
    jpg = png.with_suffix(".jpg")
    subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", str(quality), str(png), "--out", str(jpg)],
                   check=True, capture_output=True)
    return jpg


def build(root: Path, key: str, variety: str, seed: int, over: dict, views: list[str]) -> dict:
    t0 = time.perf_counter()
    pot = generate(PotatoParams.preset(variety, seed=seed, **over))
    print(f"[{key}] generated in {time.perf_counter() - t0:.1f}s\n{report(pot)}", flush=True)
    photo = root / f"{key}.png"
    if not photo.exists():
        write_png(photo, render(pot.meshes, width=1200, height=900))
        to_jpeg(photo)
    # web assets: coarse mesh + baked textures (+ a text-only geometry file for the page)
    (root / f"{key}.json").write_text(json.dumps(web_json(pot), separators=(",", ":")))
    if not (root / f"{key}.glb").exists():
        base8, nmap8 = bake_web_textures(pot, width=2048)
        base_png = root / f"{key}_base.png"
        base_png.write_bytes(encode_png(base8))
        jpg = to_jpeg(base_png, 90)
        tex, mime = (jpg.read_bytes(), "image/jpeg") if jpg else (base_png.read_bytes(), "image/png")
        write_web_glb(pot, root / f"{key}.glb", texture=tex, texture_mime=mime)
        nm = root / f"{key}_normal.png"
        nm.write_bytes(encode_png(nmap8))
        to_jpeg(nm, 92)
    infos = {}
    for name in views:
        meshes, overlays, info = VIEWS[name](pot)
        infos[name] = info
        img = root / f"{key}_{name}.png"
        if not img.exists():
            write_png(img, render(meshes, width=960, height=720, overlays=overlays))
            to_jpeg(img)
        print(f"  view {name}: {info}", flush=True)
    entry = dict(key=key, variety=variety, seed=seed, overrides=over, views=views, view_info=infos,
                 stats={k: pot.stats[k] for k in STAT_KEYS if k in pot.stats},
                 shape=pot.shape, timings=pot.timings,
                 eyes=[dict(node=e.node, t=e.t, azimuth=e.azimuth, apex_distance=e.apex_distance)
                       for e in pot.eyes])
    (root / f"{key}_meta.json").write_text(json.dumps(_jsonable(entry), indent=1, ensure_ascii=False))
    print(f"[{key}] done in {time.perf_counter() - t0:.1f}s", flush=True)
    return entry


def main(out: str = "out/gallery", *keys: str) -> None:
    root = Path(out)
    root.mkdir(parents=True, exist_ok=True)
    unknown = set(keys) - {g[0] for g in GALLERY}
    if unknown:
        raise SystemExit(f"unknown gallery keys: {sorted(unknown)}")
    for key, variety, seed, over, views in GALLERY:
        if not keys or key in keys:
            build(root, key, variety, seed, over, views)
    # merge: per-entry metadata wins over an older gallery.json
    index = root / "gallery.json"
    old = {e["key"]: e for e in json.loads(index.read_text())} if index.exists() else {}
    entries = []
    for key, *_ in GALLERY:
        meta = root / f"{key}_meta.json"
        if meta.exists():
            entries.append(json.loads(meta.read_text()))
        elif key in old:
            entries.append(old[key])
    index.write_text(json.dumps(entries, indent=1, ensure_ascii=False))

if __name__ == "__main__":
    main(*sys.argv[1:])
