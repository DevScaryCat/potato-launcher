"""Pictures for the README: a harvest drawn from the whole law, and one potato morphing from draw to draw.

    python examples/readme.py [docs/img [harvest|morph ...]] [--jobs 6]

* ``harvest.jpg``: ``n`` potatoes with ``PotatoParams.random`` (class weights
  tempered to T = ∞, every class equally often; skins uniform), each grown
  through the whole pipeline and laid on one table in its stable pose.  The
  seed is the first one whose draws hold all 17 classes (printed).
* ``morph.gif``: keyframes θ_k drawn from the law (T = ∞ over the 15 classes
  the formula draws by itself – fingers and knobs come from the later
  growth stage), joined by the segments of ``interpolate`` in natural
  coordinates.  The random sphere's field moves on the great circle
  cos φ s_k + sin φ s_{k+1}, so every frame's G has the law of G, and every
  frame is certified (``embed_certified``).  Clay colour, fixed camera, so
  sizes are true.  Needs ``ffmpeg``.

Frames are rendered in parallel processes; JPEGs come from ``sips`` (macOS).
"""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from potato_launcher import PotatoParams, generate
from potato_launcher.harvest import lay_out, seeds
from potato_launcher.mesh import Mesh, icosphere_hierarchy
from potato_launcher.morphospace import MIXTURE, SHAPES, embed_certified, interpolate, sample_mixture
from potato_launcher.random_fields import great_circle, isotropic_field
from potato_launcher.render import render, write_png
from potato_launcher.skin import srgb_to_linear

CLAY = srgb_to_linear(np.array([0.82, 0.64, 0.44]))      # the page's formula colour
SIGMA_G = 0.03
FORMULA_ONLY = {k: v for k, v in MIXTURE.items() if k not in ("digitate", "tuberosed")}


def to_jpeg(png: Path, quality: int = 90) -> None:
    if shutil.which("sips"):
        subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", str(quality), str(png),
                        "--out", str(png.with_suffix(".jpg"))], check=True, capture_output=True)


# ---------------------------------------------------------------------------
# the harvest
# ---------------------------------------------------------------------------

def _grow(seed: int):
    pot = generate(PotatoParams.random(seed, temperature=math.inf, detail=6, conformal_uv=False, analysis=False))
    return pot.tuber, pot.params.variety, pot.params.shape_class, pot.stats["shape_class"], \
        pot.stats["embedding_certified"]


def harvest(root: Path, n: int = 40, columns: int = 10, jobs: int = 6) -> None:
    for s in range(1000):                     # the first seed whose n draws hold every class
        drawn = [PotatoParams.random(k, temperature=math.inf).shape_class for k in seeds(s, n)]
        if len(set(drawn)) == len(SHAPES):
            break
    print(f"harvest: seed {s}, {n} potatoes, all {len(SHAPES)} classes drawn", flush=True)
    t0 = time.perf_counter()
    cache = root / f"harvest_{s}_{n}.npz"            # the grown tubers, to frame the picture again quickly
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        grown = [(Mesh(z[f"V{k}"], z[f"F{k}"], z[f"C{k}"], name="tuber"), *z["info"][k]) for k in range(n)]
        grown = [(m, skin, c, got, ok == "True") for m, skin, c, got, ok in grown]
    else:
        with ProcessPoolExecutor(jobs) as ex:
            grown = list(ex.map(_grow, seeds(s, n)))
        np.savez_compressed(cache, info=np.array([g[1:] for g in grown], dtype=str),
                            **{f"{a}{k}": getattr(g[0], b) for k, g in enumerate(grown)
                               for a, b in (("V", "vertices"), ("F", "faces"), ("C", "colors"))})
    for k, (_, skin, c, got, ok) in enumerate(grown):
        print(f"  {k + 1:2d} {c:12s} {skin:11s} read as {got:12s} certified {ok}", flush=True)
    same = sum(g[2] == g[3] for g in grown)
    print(f"  read back as drawn {same}/{n}, all certified {all(g[4] for g in grown)}"
          f" ({time.perf_counter() - t0:.0f}s)", flush=True)
    meshes = lay_out([g[0] for g in grown], columns, gap=0.24)
    png = root / "harvest.png"
    write_png(png, render(meshes, width=1600, height=640, azimuth=-90, elevation=62, fov=18, fill=0.96,
                          ao_samples=32, ground_ao_samples=48))
    to_jpeg(png, 88)
    print(f"harvest: wrote {png} ({time.perf_counter() - t0:.0f}s)", flush=True)


# ---------------------------------------------------------------------------
# the morph
# ---------------------------------------------------------------------------

def keyframes(k: int, level: int = 5):
    """The first seed whose ``k`` draws are ``k`` different classes, at least half of them unusual."""
    H = icosphere_hierarchy(level)
    U = H.vertices[: H.counts[level]]
    for seed in range(1000):
        rng = np.random.default_rng(seed)
        draws = [sample_mixture(rng, spread=1.0, margin=1.0 + 3 * SIGMA_G, weights=FORMULA_ONLY,
                                temperature=math.inf) for _ in range(k)]
        names = [c for c, _ in draws]
        unusual = sum(c not in ("compressed", "round", "ovoid", "obovoid", "elliptic", "oblong", "long_oblong",
                                "elongated") for c in names)
        if len(set(names)) == k and 2 * unusual >= k and "spiral" in names:
            fields = [isotropic_field(U, rng, lmin=3, lmax=6, spectral_index=4.0) for _ in range(k)]
            return seed, draws, fields, U, H.faces[level]
    raise RuntimeError("no seed found")


def _pose(X: np.ndarray) -> np.ndarray:
    """Lie on the side: the formula's N₂ (thickness, T ≤ W) is vertical; centred, on the table."""
    lo, hi = X.min(0), X.max(0)
    return X - np.array([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), lo[2]])


def _frame(args):
    i, X, F, box, out = args
    mesh = Mesh(X, F, np.tile(CLAY, (len(X), 1)), name="clay", material="skin")
    write_png(out / f"f{i:04d}.png", render([mesh], width=480, height=320, azimuth=-64, elevation=36, fov=24,
                                            fill=0.86, ao_samples=24, ground_ao_samples=40, frame_points=box))
    return i


def morph(root: Path, k: int = 8, steps: int = 20, hold: int = 10, fps: int = 16, jobs: int = 6) -> None:
    t0 = time.perf_counter()
    seed, draws, fields, U, F = keyframes(k)
    print(f"morph: seed {seed}, keyframes {[c for c, _ in draws]}", flush=True)
    frames = []
    for j in range(k):                                  # θ_j → θ_{j+1}, the last back to the first
        (ca, a), (cb, b) = draws[j], draws[(j + 1) % k]
        sa, sb = fields[j], fields[(j + 1) % k]
        for _ in range(hold):
            frames.append((a, sa))
        for m in range(1, steps):
            t = m / steps
            t = t * t * (3 - 2 * t)                       # ease in and out
            frames.append((interpolate(a, b, t), great_circle(sa, sb, t)))
    Xs, lam = [], []
    for sh, s in frames:
        e = embed_certified(U, sh, radial=np.exp(SIGMA_G * s - 0.5 * SIGMA_G ** 2))
        assert e.certificate.certified
        lam.append(e.shape.bend / sh.bend if sh.bend > 0 else 1.0)
        Xs.append(_pose(e.X))
    lo = np.min([X.min(0) for X in Xs], 0)
    hi = np.max([X.max(0) for X in Xs], 0)
    box = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])])
    print(f"morph: {len(frames)} frames, every one certified; axis straightened (λ < 1) on"
          f" {sum(v < 1 for v in lam)} of them ({time.perf_counter() - t0:.0f}s)", flush=True)
    tmp = Path(tempfile.mkdtemp(prefix="morph_"))
    first = [i for i in range(len(Xs)) if i == 0 or frames[i][0] is not frames[i - 1][0]]   # holds repeat a frame
    with ProcessPoolExecutor(jobs) as ex:
        for n, i in enumerate(ex.map(_frame, [(i, Xs[i], F, box, tmp) for i in first])):
            if n % 30 == 0:
                print(f"  frame {n}/{len(first)} ({time.perf_counter() - t0:.0f}s)", flush=True)
    for i in range(len(Xs)):
        if i not in first:
            shutil.copy(tmp / f"f{i - 1:04d}.png", tmp / f"f{i:04d}.png")
    gif = root / "morph.gif"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(tmp / "f%04d.png"),
                    "-vf", "split[a][b];[a]palettegen=max_colors=160:stats_mode=full[p];"
                           "[b][p]paletteuse=dither=sierra2_4a:diff_mode=rectangle",
                    "-loop", "0", str(gif)], check=True)
    shutil.rmtree(tmp)
    print(f"morph: wrote {gif}, {gif.stat().st_size / 1e6:.1f} MB ({time.perf_counter() - t0:.0f}s)", flush=True)


def main(*argv: str) -> None:
    args = [a for a in argv if not a.startswith("--")]
    jobs = next((int(a.split("=")[1]) for a in argv if a.startswith("--jobs=")), 6)
    root = Path(args[0] if args else "docs/img")
    root.mkdir(parents=True, exist_ok=True)
    parts = args[1:] or ["harvest", "morph"]
    if "morph" in parts:
        morph(root, jobs=jobs)
    if "harvest" in parts:
        harvest(root, jobs=jobs)


if __name__ == "__main__":
    main(*sys.argv[1:])
