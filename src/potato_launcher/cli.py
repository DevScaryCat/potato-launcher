"""Command line interface: ``potato-launcher generate | peel | harvest | shapes | varieties | views``."""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from .conformal import bake_texture
from .export import encode_png, write_glb, write_obj, write_ply, write_stl
from .morphospace import GENERAL, SHAPE_NAMES, SHAPES, UNUSUAL, certify_shape
from .potato import Potato, PotatoParams, generate
from .skin import linear_to_srgb
from .varieties import VARIETIES
from .web import potato_uv


def conformal_uv(pot: Potato):
    """Seam-split equirectangular UVs of the conformal map (north pole = apical bud)."""
    return potato_uv(pot)


def save_glb(pot: Potato, path, texture_path=None, bake: bool = False, bake_height: int = 1024) -> None:
    uv = conformal_uv(pot)
    tex, mime = None, "image/png"
    if uv is not None and texture_path:
        tex = Path(texture_path).read_bytes()
        mime = "image/jpeg" if str(texture_path).lower().endswith((".jpg", ".jpeg")) else "image/png"
    elif uv is not None and bake:
        src, UV, F2 = uv
        img = bake_texture(UV, F2, pot.tuber.colors[src], 2 * bake_height, bake_height)
        tex = encode_png((linear_to_srgb(img) * 255 + 0.5).astype(np.uint8))
    write_glb(path, pot.meshes, uv=uv, texture=tex, texture_mime=mime)


def report(pot: Potato) -> str:
    s = pot.stats
    ok = lambda b: "✓" if b else "✗"  # noqa: E731
    four_pi = 4 * np.pi
    lines = [
        f"  variety {pot.params.variety}, seed {pot.params.seed}: "
        f"{s['length_mm']:.0f} × {s['width_mm']:.0f} × {s['thickness_mm']:.0f} mm, "
        f"{s['volume_cm3']:.0f} cm³ ≈ {s['mass_g']:.0f} g, sphericity {s['sphericity']:.3f}",
        f"  mesh: {s['vertices']:,} vertices, {s['faces']:,} faces, χ = {s['euler_characteristic']}",
        f"  shape: {_theta_line(pot.shape['theta'])}",
        f"         {_drawn(pot)}read back as '{SHAPE_NAMES[s['shape_class']][0]}' ({SHAPE_NAMES[s['shape_class']][1]}),"
        f" axis length / width = {s['aspect']:.2f}",
        f"  eyes: {s['eyes']} on a {pot.params.divergence_deg:.3f}° spiral; knobs {s.get('knobs', 0)},"
        f" fingers {s.get('fingers', 0)}",
        "  theorems checked on this potato:",
        f"    Embedding      shape formula: max κr = {s['embedding_max_kr']:.2f} < 1, ∫κ = "
        f"{s['embedding_total_curvature']:.2f}{' ≤ π/2' if s['embedding_corollary'] else ''},"
        f" pairwise certificate {'holds' if s['embedding_certified'] else 'fails'} {ok(s['embedding_certified'])}",
        f"    Gauss–Bonnet   Σ angle defects = {s['gauss_bonnet_total_curvature']:.10f}  (4π = {four_pi:.10f}) "
        f"{ok(s['gauss_bonnet_error'] < 1e-8)}",
    ]
    if "delaunay_min_weight" in s:
        lines.append(
            f"    Max principle  {s['negative_weight_edges_lv6']:,} edges with cot α + cot β < 0 → intrinsic Delaunay "
            f"({s['delaunay_flips_lv6']:,} flips): min weight {s['delaunay_min_weight']:.1e} ≥ 0 "
            f"{ok(s['delaunay_min_weight'] >= 0)}")
    if "relief_min_stretch" in s:
        lines.append(
            f"    Immersion      relief X + h n: min (1 + h κᵢ) = {s['relief_min_stretch']:.2f} > 0"
            f" (saturated by ≤ {s['relief_saturation_max_mm']:.2f} mm) {ok(s['relief_min_stretch'] > 0)}")
    if "poincare_hopf_sum" in s:
        sing = ", ".join(f"{'+' if k > 0 else ''}{k}×{c}" for k, c in s["poincare_hopf_singularities"].items())
        lines += [
            f"    Holonomy       Σ_f K_f = {s['holonomy_total']:.10f}  (2πχ) {ok(abs(s['holonomy_total'] - four_pi) < 1e-8)}",
            f"    Poincaré–Hopf  axial field: Σ ind = {s['poincare_hopf_sum']} = χ(S²)  [{sing}] "
            f"{ok(s['poincare_hopf_sum'] == 2)}",
            f"    Banchoff       lump field: {s['banchoff_extrema']} extrema − {s['banchoff_saddles']} saddles"
            f" = {s['banchoff_sum']} {ok(s['banchoff_sum'] == 2)}",
        ]
    if "qc_dilatation_mean" in s:
        lines.append(
            f"    Uniformisation conformal map to S²: mean dilatation K = {s['qc_dilatation_mean']:.3f}"
            f" (naive parametrisation {s['qc_naive_mean']:.3f}), flipped faces {s['conformal_flipped_faces']} "
            f"{ok(s['conformal_flipped_faces'] == 0)}")
    if "willmore_macro" in s:
        lines.append(f"    Willmore       body W/4π = {s['willmore_macro']:.4f} ≥ 1 (= 1 only for round spheres) "
                     f"{ok(s['willmore_macro'] >= 1 - 1e-3)}")
    if s.get("knobs") or s.get("fingers"):
        lines.append(f"    Reynolds       growth flows added {s['growth_volume_cm3']:.2f} cm³ = ∫∫ div v"
                     " (flux through the skin)")
    return "\n".join(lines)


def _drawn(pot: Potato) -> str:
    c = pot.params.shape_class
    return f"drawn from '{SHAPE_NAMES[c][0]}', " if c in SHAPE_NAMES else ""


def _theta_line(t: dict) -> str:
    """θ in one line: only the parameters that are not at their neutral value."""
    parts = [f"L = {t['length']:.0f} mm", f"W/L = {t['width_ratio']:.2f}", f"T/W = {t['flatness']:.2f}",
             f"p = {t['bluntness']:.2f}"]
    for k, sym in (("egg", "ε"), ("spindle", "ζ"), ("club", "χ"), ("bend", "β"), ("sickle", "σ"), ("coil", "ω"),
                   ("twist", "twist")):
        if abs(t[k]) > 5e-3:
            parts.append(f"{sym} = {t[k]:+.2f}")
    if t["necks"]:
        parts.append(f"k = {t['necks']}, δ = {t['neck_depth']:.2f}")
    return ", ".join(parts)


def _jsonable(o):
    """Plain JSON: numpy scalars and arrays to Python, ±inf and nan to null (JSON has no such numbers)."""
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, np.integer)):
        o = o.item()
    if isinstance(o, float) and not math.isfinite(o):
        return None
    return o


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="potato-launcher", description="Mathematical potato generator")
    sub = ap.add_subparsers(dest="cmd", required=True)

    g = sub.add_parser("generate", help="generate one potato")
    _potato_options(g, detail=7)
    g.add_argument("-o", "--output", default="potato.glb", help="GLB output (glTF 2.0)")
    g.add_argument("--png", help="also render a preview image")
    g.add_argument("--view", action="append", default=[], metavar="NAME",
                   help="also render a mathematical view next to --png (repeatable; see `potato-launcher views`)")
    g.add_argument("--ply")
    g.add_argument("--obj")
    g.add_argument("--stl", help="watertight mesh for 3-D printing (mm)")
    g.add_argument("--json", help="write parameters and statistics")
    g.add_argument("--texture", help="PNG/JPEG equirectangular skin texture to map with the conformal UVs")
    g.add_argument("--bake-texture", action="store_true", help="bake the procedural skin into a texture")
    g.add_argument("--quiet", action="store_true")

    h = sub.add_parser("harvest", help="grow n potatoes drawn from the whole law and lay them on one table")
    h.add_argument("-n", type=int, default=24, help="number of potatoes")
    h.add_argument("--seed", type=int, default=0)
    h.add_argument("--temperature", type=float, default=math.inf,
                   help="class weights π^(1/T): 1 = the mixture, inf = every class equally often (default)")
    h.add_argument("--variation", type=float, default=1.0, help="spread of each class's law")
    h.add_argument("--detail", type=int, default=6, help="icosphere level of each potato (default 6)")
    h.add_argument("--columns", type=int, help="potatoes per row (default ≈ √(1.6 n))")
    h.add_argument("--png", default="harvest.png", help="picture of the whole harvest")
    h.add_argument("--width", type=int, default=1600)
    h.add_argument("--height", type=int, default=900)
    h.add_argument("--json", help="write θ, the class drawn and read back, and the certificate of every potato")
    h.add_argument("--quiet", action="store_true")

    pe = sub.add_parser("peel", help="peel one potato: flesh lost at a given depth, and the skin in one spiral strip")
    _potato_options(pe, detail=6)
    pe.add_argument("--width", type=float, default=15.0, help="width of the strip in mm (default 15)")
    pe.add_argument("--depth", type=float, default=1.0, help="thickness of the peel in mm (default 1)")
    pe.add_argument("--png", help="picture: the potato peeled part way, the strip laid flat beside it")
    pe.add_argument("--progress", type=float, default=0.45, help="how far the picture is peeled, 0–1 (default 0.45)")
    pe.add_argument("--svg", help="outline of the whole strip laid flat (mm)")
    pe.add_argument("--json", help="write the numbers")
    pe.add_argument("--quiet", action="store_true")

    sub.add_parser("varieties", help="list presets")
    sub.add_parser("shapes", help="list the CIP tuber shapes and their parameters")
    sub.add_parser("views", help="list mathematical views")

    a = ap.parse_args(argv)
    if a.cmd == "views":
        from .viz import VIEWS
        for k, fn in VIEWS.items():
            print(f"{k:12s} {(fn.__doc__ or '').strip().splitlines()[0]}")
        return 0
    if a.cmd == "varieties":
        for k, v in VARIETIES.items():
            print(f"{k:12s} length {v['length']:.0f} mm, W/L {v['width_ratio']:.2f}, T/W {v['flatness']:.2f}")
        return 0
    if a.cmd == "shapes":
        for group, keys in (("general", GENERAL), ("unusual", UNUSUAL)):
            print(f"{group} tuber shapes (CIP):")
            for k in keys:
                sh = SHAPES[k]
                c = certify_shape(sh)
                extra = (f", {sh.fingers} fingers" if sh.fingers else "") + (", knobs" if sh.knobbiness else "")
                print(f"  {k:12s} {SHAPE_NAMES[k][1]:7s} {_theta_line(sh.to_dict())}{extra}"
                      f"   [κr ≤ {c.max_kr:.2f}, ∫κ = {c.total_curvature:.2f}, certified {'✓' if c.certified else '✗'}]")
        return 0

    if a.cmd == "harvest":
        return _harvest(a)

    if a.random and a.shape:
        ap.error("--random draws the shape class; leave out --shape")
    p = _params(a)
    if a.cmd == "peel":
        return _peel(a, p)
    log = None if a.quiet else print
    t0 = time.perf_counter()
    if log:
        what = f"drawn from the whole law (T = {a.temperature:g})" if a.random else \
            (f"of {a.shape} shape" if a.shape else "")
        print(f"growing a {p.variety} potato {what} (seed {a.seed}, level {a.detail}) …".replace("  ", " "))
    pot = generate(p, log=log)
    if log:
        print(f"done in {time.perf_counter() - t0:.1f}s\n" + report(pot))
    save_glb(pot, a.output, texture_path=a.texture, bake=a.bake_texture)
    if a.png:
        from .render import render, write_png
        write_png(a.png, render(pot.meshes))
        if a.view:
            from .viz import VIEWS
            stem = Path(a.png)
            for name in a.view:
                meshes, overlays, info = VIEWS[name](pot)
                out = stem.with_name(f"{stem.stem}_{name}{stem.suffix}")
                write_png(out, render(meshes, overlays=overlays))
                if log:
                    print(f"  view {name}: {out}  " + ", ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}"
                                                             for k, v in info.items()))
    if a.ply:
        write_ply(a.ply, pot.meshes)
    if a.obj:
        write_obj(a.obj, pot.meshes)
    if a.stl:
        write_stl(a.stl, pot.meshes)
    if a.json:
        Path(a.json).write_text(json.dumps(_jsonable({"params": p.to_dict(), "shape": pot.shape, "stats": pot.stats,
                                                      "eyes": [{"node": e.node, "t": e.t, "azimuth": e.azimuth,
                                                                "position": e.position, "apex_distance": e.apex_distance,
                                                                "knob_height": e.knob_height,
                                                                "finger_length": e.finger_length}
                                                               for e in pot.eyes]}), indent=2, ensure_ascii=False))
    if log:
        print(f"wrote {a.output}" + "".join(f", {x}" for x in (a.png, a.ply, a.obj, a.stl, a.json) if x))
    return 0


def _potato_options(g, detail: int) -> None:
    g.add_argument("--variety", choices=sorted(VARIETIES), help="cultivar preset (default: russet; random with --random)")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--detail", type=int, default=detail,
                   help=f"icosphere level (6: fast preview, 7: fine; default {detail})")
    g.add_argument("--shape", choices=list(SHAPES), help="use a CIP tuber shape as the mean shape (see `potato-launcher shapes`)")
    g.add_argument("--random", action="store_true",
                   help="draw the shape class, the individual θ and the skin from the whole law (seeded by --seed)")
    g.add_argument("--temperature", type=float, default=1.0,
                   help="with --random: class weights π^(1/T); 1 = the mixture, inf = every class equally often")
    g.add_argument("--variation", type=float, help="spread of the shape law (0: exactly the mean shape)")
    g.add_argument("--knobbiness", type=float)
    g.add_argument("--fingers", type=int)
    g.add_argument("--dirt", type=float)
    g.add_argument("--greening", type=float)
    g.add_argument("--russet-model", choices=["fracture", "turing"])


def _params(a) -> PotatoParams:
    extra = dict(seed=a.seed, detail=a.detail, knobbiness=a.knobbiness, fingers=a.fingers, dirt=a.dirt,
                 greening=a.greening, russet_model=a.russet_model)
    if a.random:
        return PotatoParams.random(temperature=a.temperature, spread=1.0 if a.variation is None else a.variation,
                                   variety=a.variety, **extra)
    return PotatoParams.preset(a.variety or "russet", shape=a.shape, variation=a.variation, **extra)


def peel_report(pot: Potato, pl) -> str:
    """The numbers of :func:`potato_launcher.peel.peel` as text."""
    ball_area = (36.0 * math.pi * pl.volume ** 2) ** (1.0 / 3.0)
    deep = sum(e.depth > pl.depth for e in pot.eyes)
    lo, mid, hi = pl.spacing
    turn = ", ".join(f"{x / (2 * math.pi):+.2f}" for x in pl.turning[:6])
    gb = ", ".join(f"{1 - x / (2 * math.pi):+.2f}" for x in pl.cap_curvature[:6])
    more = " …" if len(pl.turning) > 6 else ""
    lines = [
        f"  skin area A        {pl.area:,.0f} mm²   (a ball of the same volume: {ball_area:,.0f} mm²)",
        f"  mean curvature     M = ∫H dA = {pl.mean_curvature:.1f} mm,  ∫K dA = 4π × {pl.gauss_curvature / (4 * math.pi):.4f}",
        f"  flesh lost at h    {pl.removed / 1000:.1f} cm³ = {100 * pl.removed_fraction:.1f} % of {pl.volume / 1000:.1f} cm³"
        f"   (Steiner: A h − M h² + 4π h³/3)",
        f"                     {100 * pl.excess_over_ball:+.0f} % against a ball of the same volume",
        f"  Steiner holds for  h < {pl.reach:.1f} mm  (1/κ, 99.9th percentile of κ₁)",
        f"  eyes left          {deep} of {len(pot.eyes)} are deeper than {pl.depth:g} mm",
        f"  strip              {pl.length / 1000:.2f} m long (A/w = {pl.area / pl.width / 1000:.2f} m), {pl.turns:.1f} turns",
        f"  width              {lo:.2f}–{hi:.2f} w between turns (5–95 %, median {mid:.3f})",
        f"  strips needed      {pl.pieces}  (maxima of the distance with persistence ≥ w)",
        f"  laid flat          turning per turn / 2π: {turn}{more}",
        f"                     Gauss–Bonnet 1 − ∫_cap K / 2π: {gb}{more}",
    ]
    return "\n".join(lines)


def _peel(a, p: PotatoParams) -> int:
    from .peel import flat_svg, peel, peel_scene

    log = None if a.quiet else print
    t0 = time.perf_counter()
    if log:
        print(f"growing a {p.variety} potato (seed {a.seed}, level {a.detail}) …")
    pot = generate(p, log=None)
    pl = peel(pot, width=a.width, depth=a.depth)
    if log:
        print(f"peeled the potato ({pot.stats['shape_class']}, {pot.stats['length_mm']:.0f} mm long): "
              f"strip {a.width:g} mm wide and {a.depth:g} mm thick ({time.perf_counter() - t0:.1f}s)")
        print(peel_report(pot, pl))
    if a.png:
        from .render import render, write_png
        write_png(a.png, render(peel_scene(pot, pl, progress=a.progress), width=1200, height=800,
                                azimuth=-70, elevation=38, fov=26, fill=0.86))
    if a.svg:
        Path(a.svg).write_text(flat_svg(pl))
    if a.json:
        Path(a.json).write_text(json.dumps(_jsonable({"params": p.to_dict(), "peel": pl.to_dict(),
                                                      "turning": pl.turning, "cap_curvature": pl.cap_curvature}),
                                           indent=2, ensure_ascii=False))
    if log and (a.png or a.svg or a.json):
        print("wrote " + ", ".join(x for x in (a.png, a.svg, a.json) if x))
    return 0


def _pad(text: str, width: int) -> str:
    """Left-justify for a terminal: East Asian wide characters take two columns."""
    import unicodedata
    cols = sum(2 if unicodedata.east_asian_width(ch) in "WF" else 1 for ch in text)
    return text + " " * max(0, width - cols)


def _harvest(a) -> int:
    from .harvest import harvest, lay_out
    from .render import render, write_png

    t0 = time.perf_counter()
    temp = "∞" if math.isinf(a.temperature) else f"{a.temperature:g}"
    if not a.quiet:
        print(f"harvest of {a.n} potatoes drawn from the whole law (seed {a.seed}, T = {temp}, level {a.detail})")
        print(f"  {'#':>3}  {'seed':>10}  {'drawn from':<24} {'skin':<11} {'read back as':<26} {'size (mm)':<16}"
              f" {'mass':>6}  embedding")

    def log(pot, k):
        if a.quiet:
            return
        s, c = pot.stats, pot.params.shape_class
        same = "✓" if s["shape_class"] == c else "→"
        print(f"  {k + 1:>3}  {pot.params.seed:>10}  {_pad(c + ' ' + SHAPE_NAMES[c][1], 24)} {pot.params.variety:<11}"
              f" {same} {_pad(s['shape_class'] + ' ' + SHAPE_NAMES[s['shape_class']][1], 24)}"
              f" {s['length_mm']:3.0f} × {s['width_mm']:3.0f} × {s['thickness_mm']:3.0f}  {s['mass_g']:4.0f} g"
              f"  {'certified ✓' if s['embedding_certified'] else '✗'}", flush=True)

    pots = harvest(a.n, a.seed, temperature=a.temperature, spread=a.variation, detail=a.detail, log=log)
    drawn = [p.params.shape_class for p in pots]
    read = [p.stats["shape_class"] for p in pots]
    if not a.quiet:
        print(f"  read back as drawn: {sum(x == y for x, y in zip(drawn, read))}/{len(pots)}, classes drawn:"
              f" {len(set(drawn))} of 17, all certified: {all(p.stats['embedding_certified'] for p in pots)}")
    if a.png:
        meshes = lay_out([p.tuber for p in pots], a.columns)
        write_png(a.png, render(meshes, width=a.width, height=a.height, azimuth=-90, elevation=60, fov=20,
                                fill=0.9))
    if a.json:
        Path(a.json).write_text(json.dumps(_jsonable([dict(
            seed=p.params.seed, variety=p.params.variety, drawn=p.params.shape_class, read_as=p.stats["shape_class"],
            theta=p.shape["theta"], certificate=p.shape["certificate"], descriptors=p.shape["descriptors"],
            size_mm=[p.stats["length_mm"], p.stats["width_mm"], p.stats["thickness_mm"]], mass_g=p.stats["mass_g"])
            for p in pots]), indent=1, ensure_ascii=False))
    if not a.quiet:
        print(f"done in {time.perf_counter() - t0:.0f}s; wrote " + ", ".join(x for x in (a.png, a.json) if x))
    return 0


if __name__ == "__main__":
    sys.exit(main())
