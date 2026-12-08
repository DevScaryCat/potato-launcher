"""The shape formula at work: deformation modes, the CIP atlas and a mixed basket.

    python examples/atlas.py [out/atlas [modes|atlas|basket ...]]

Writes

* ``mode_<name>.png``: the canonical potato θ₀ with one parameter swept (the
  bare formula, no randomness, plain clay) – what each term of X_θ does;
* ``<class>.png``: one potato for each of the 17 CIP tuber shapes – the class
  mean with a small spread, through the whole pipeline (relief, eyes, skin);
* ``basket_<k>.png``: 24 individuals drawn from the class mixture
  Σ_c π_c · law(θ_c), each with a random cultivar skin;
* ``atlas.json``: θ, the embedding certificate, the descriptors and the class
  read back for every image, and (part ``readback``) the confusion matrix of
  the classifier over the law of each class.

On macOS ``sips`` also writes JPEG copies for the web page.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from potato_launcher import PotatoParams, generate
from potato_launcher.cli import _jsonable
from potato_launcher.flow import flow, random_rkhs_field
from potato_launcher.mesh import Mesh, icosphere_hierarchy
from potato_launcher.morphospace import (CANONICAL, GENERAL, SHAPE_NAMES, SHAPES, UNUSUAL, classify, descriptors, embed,
                                   embed_certified, sample, sample_mixture)
from potato_launcher.random_fields import gaussian_random_sphere
from potato_launcher.render import render, write_png
from potato_launcher.skin import srgb_to_linear
from potato_launcher.varieties import VARIETIES

CLAY = srgb_to_linear(np.array([0.86, 0.76, 0.58]))

# parameter, values, label, extra fixed parameters, camera elevation
MODES = [
    ("width_ratio", [0.42, 0.55, 0.68, 0.84, 1.02], "W/L", {}, 52),
    ("flatness", [0.45, 0.6, 0.75, 0.9, 1.0], "T/W", {}, 14),
    ("bluntness", [2.0, 2.4, 3.0, 3.8, 5.0], "p", {"width_ratio": 0.55}, 52),
    ("egg", [-0.4, -0.2, 0.0, 0.2, 0.4], "ε", {}, 52),
    ("spindle", [-0.6, -0.3, 0.0, 0.15, 0.3], "ζ", {"width_ratio": 0.5}, 52),
    ("club", [-0.3, -0.15, 0.0, 0.15, 0.3], "χ", {"width_ratio": 0.5, "egg": 0.5}, 52),
    ("necks", [0, 1, 2, 3, 4], "k", {"neck_depth": 0.3, "width_ratio": 0.45, "bluntness": 3.0}, 52),
    ("bend", [0.0, 0.4, 0.8, 1.2, 1.55], "β", {"width_ratio": 0.42, "bluntness": 2.6}, 75),
    ("sickle", [0.0, 0.25, 0.5, 0.75, 1.0], "σ", {"width_ratio": 0.36, "bend": 0.2}, 75),
    ("coil", [0.0, 1.3, 2.6, 3.9, 5.2], "ω", {"width_ratio": 0.26, "flatness": 0.80, "bend": 4.4, "length": 130.0}, 40),
    ("twist", [0.0, 0.8, 1.6, 2.4, 3.2], "twist", {"width_ratio": 0.45, "flatness": 0.55, "length": 110.0}, 34),
]

SKIN = "sumi"                       # one skin for the atlas, so that only the shape changes


def to_jpeg(png: Path, quality: int = 88) -> None:
    if shutil.which("sips"):
        subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", str(quality), str(png),
                        "--out", str(png.with_suffix(".jpg"))], check=True, capture_output=True)


def modes(root: Path) -> list[dict]:
    """Each strip: θ₀ with one parameter swept, laid side by side on the table."""
    lv = 5
    H = icosphere_hierarchy(lv)
    U, F = H.vertices[: H.counts[lv]], H.faces[lv]
    out = []
    for name, values, label, extra, elev in MODES:
        meshes, info, x0 = [], [], 0.0
        for v in values:
            sh = CANONICAL.replace(**{**extra, name: v})
            e = embed(U, sh)
            X = e.X - 0.5 * (e.X.min(0) + e.X.max(0))
            X[:, 2] -= X[:, 2].min()
            w = X[:, 0].max() - X[:, 0].min()
            X[:, 0] += x0 + 0.5 * w
            x0 += w + 0.16 * CANONICAL.length
            meshes.append(Mesh(X, F, np.tile(CLAY, (len(X), 1)), name="clay", material="skin"))
            d = descriptors(e.X, e.x)
            info.append(dict(value=v, certified=e.certificate.certified, max_kr=e.certificate.max_kr,
                             total_curvature=e.certificate.total_curvature, read_as=classify(d)))
        png = root / f"mode_{name}.png"
        write_png(png, render(meshes, width=1500, height=330, azimuth=-90, elevation=elev, fov=22, fill=0.92,
                              ao_samples=24, ground_ao_samples=40))
        to_jpeg(png)
        out.append(dict(param=name, label=label, values=values, fixed=extra, shapes=info))
        print(f"mode {name}: {[i['read_as'] for i in info]}", flush=True)
    return out


def _potato_png(pot, path: Path, width=720, height=540) -> None:
    write_png(path, render(pot.meshes, width=width, height=height, elevation=34, fill=0.74))
    to_jpeg(path)


def _record(pot, key: str, cls: str | None) -> dict:
    s = pot.stats
    return dict(key=key, intended=cls, read_as=s["shape_class"], variety=pot.params.variety, seed=pot.params.seed,
                theta=pot.shape["theta"], certificate=pot.shape["certificate"], descriptors=pot.shape["descriptors"],
                size_mm=[s["length_mm"], s["width_mm"], s["thickness_mm"]], mass_g=s["mass_g"],
                knobs=s.get("knobs", 0), fingers=s.get("fingers", 0))


def atlas(root: Path) -> list[dict]:
    """The 17 CIP classes: the class mean with a small spread, through the whole pipeline."""
    out = []
    for cls in GENERAL + UNUSUAL:
        t0 = time.perf_counter()
        for seed in range(1, 12):              # the first seed whose individual still reads as its class
            pot = generate(PotatoParams.preset(SKIN, shape=cls, seed=seed, detail=6, variation=0.25,
                                               conformal_uv=False, analysis=False))
            if pot.stats["shape_class"] == cls:
                break
        _potato_png(pot, root / f"{cls}.png")
        rec = _record(pot, cls, cls)
        rec.update(en=SHAPE_NAMES[cls][0], ko=SHAPE_NAMES[cls][1], mean=SHAPES[cls].to_dict())
        out.append(rec)
        print(f"atlas {cls}: seed {seed}, read as {rec['read_as']} ({time.perf_counter() - t0:.0f}s)", flush=True)
    return out


def basket(root: Path, n: int = 24, seed: int = 2026) -> list[dict]:
    """Draws from the class mixture; every individual also gets a random cultivar skin."""
    rng = np.random.default_rng(seed)
    skins = sorted(VARIETIES)
    out = []
    for k in range(n):
        cls, sh = sample_mixture(rng, spread=1.0, margin=1.15)
        skin = skins[int(rng.integers(len(skins)))]
        params = PotatoParams.preset(skin, seed=int(rng.integers(1 << 30)), detail=6, variation=0.0,
                                     conformal_uv=False, analysis=False, **sh.to_dict(), shape_class=cls)
        pot = generate(params)
        _potato_png(pot, root / f"basket_{k:02d}.png", 480, 360)
        rec = _record(pot, f"basket_{k:02d}", cls)
        out.append(rec)
        print(f"basket {k:02d}: drawn {cls}, {skin} skin, read as {rec['read_as']}", flush=True)
    return out


def readback(root: Path, n: int = 16, spread: float = 0.3) -> dict:
    """Confusion matrix of the classifier over the law of each class.

    ``n`` individuals per class from ``sample(θ_c, spread)``, through the first
    two stages of the pipeline (Gaussian random sphere, RKHS diffeomorphism),
    read back from the surface alone.  Digitate and tuberosed are left out:
    they are read from the count of secondary outgrowths, not from the surface.
    """
    p0 = PotatoParams()
    H = icosphere_hierarchy(5)
    U = H.vertices[: H.counts[5]]
    names = [c for c in GENERAL + UNUSUAL if c not in ("digitate", "tuberosed")]
    M = np.zeros((len(names), len(names) + 1), int)                  # last column: read as a class outside
    for i, cls in enumerate(names):
        for k in range(n):
            rs, rg, rw = [np.random.default_rng(s) for s in np.random.SeedSequence([2026, i, k]).spawn(3)]
            sh = sample(SHAPES[cls], rs, spread, margin=1.0 + 3.0 * p0.grs_sigma)
            G = gaussian_random_sphere(U, rg, p0.grs_sigma, lmin=p0.grs_lmin, lmax=p0.grs_lmax,
                                       spectral_index=p0.grs_index)
            e = embed_certified(U, sh, radial=G)
            L = sh.length
            fld = random_rkhs_field(rw, e.X.min(0) - 0.15 * L, e.X.max(0) + 0.15 * L, width=p0.warp_width * L,
                                    n_side=4)
            fld.push *= p0.warp * L / np.sqrt((fld(e.X) ** 2).sum(1).mean())
            got = classify(descriptors(flow(e.X, fld), e.x))
            M[i, names.index(got) if got in names else -1] += 1
        print(f"readback {cls}: {M[i, i]}/{n}", flush=True)
    return dict(classes=names, n=n, spread=spread, matrix=M.tolist(),
                correct=int(np.trace(M[:, :-1])), total=int(M.sum()))


def main(out: str = "out/atlas", *parts: str) -> None:
    root = Path(out)
    root.mkdir(parents=True, exist_ok=True)
    index = root / "atlas.json"
    data = json.loads(index.read_text()) if index.exists() else {}
    for part, fn in (("modes", modes), ("atlas", atlas), ("basket", basket), ("readback", readback)):
        if not parts or part in parts:
            data[part] = fn(root)
            index.write_text(json.dumps(_jsonable(data), indent=1, ensure_ascii=False))
    data["canonical"] = CANONICAL.to_dict()
    index.write_text(json.dumps(_jsonable(data), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
