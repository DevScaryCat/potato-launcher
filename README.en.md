# tuberosum

[한국어](README.md) | **English** | [日本語](README.ja.md)

[![tests](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml/badge.svg)](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml)

A Python library for making potatoes with math.

![40 potatoes made with tuberosum harvest -n 40 --seed 0](docs/img/harvest.jpg)

The overall shape comes from a single formula with 14 parameters. Bumps, eyes and skin patterns are added on top of that surface. The parameters are sampled from a probability distribution, so a new seed gives you a new potato. The image above is `tuberosum harvest -n 40 --seed 0`.

There's a proof of when the surface can't intersect itself, and every time a potato is generated, theorems like Gauss-Bonnet are checked on the actual mesh. The math and the proofs are in [docs/MATH.md](docs/MATH.md) (in Korean).

## Example

<img width="300" align="right" src="docs/img/russet.jpg" alt="russet, seed 7">

```python
from tuberosum import PotatoParams, generate
from tuberosum.export import write_glb
from tuberosum.render import render, write_png

pot = generate(PotatoParams.preset("russet", seed=7))

write_glb("russet.glb", pot.meshes)
write_png("russet.png", render(pot.meshes))

pot.stats["shape_class"]  # 'oblong'
pot.stats["mass_g"]       # 259.8
```

The first argument of `preset` is a cultivar (`russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi`). To randomize the shape and the cultivar as well, use `PotatoParams.random(seed=7)`.

The same thing from the command line:

```bash
tuberosum generate --variety russet --seed 7 -o russet.glb --png russet.png
```

## Installation

You need Python 3.10+, numpy and scipy. It's not on PyPI yet.

```bash
pip install git+https://github.com/DevScaryCat/tuberosum.git
```

For development:

```bash
git clone https://github.com/DevScaryCat/tuberosum.git
cd tuberosum
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

ffmpeg is only needed to rebuild the README animation (`examples/readme.py`).

## Command line

```text
$ tuberosum --help
usage: tuberosum [-h] {generate,harvest,varieties,shapes,views} ...

Mathematical potato generator

positional arguments:
  {generate,harvest,varieties,shapes,views}
    generate            generate one potato
    harvest             grow n potatoes drawn from the whole law and lay them
                        on one table
    varieties           list presets
    shapes              list the CIP tuber shapes and their parameters
    views               list mathematical views

options:
  -h, --help            show this help message and exit
```

Common commands:

```bash
tuberosum generate --random --seed 7 --png potato.png       # random shape and cultivar
tuberosum generate --shape spiral --seed 3 --stl spiral.stl  # pick a shape, STL for 3D printing
tuberosum harvest -n 24 --png harvest.png                    # 24 at once
```

`--detail 6` uses a mesh a quarter of the size and is much faster (the default, 7, has 163,842 vertices). Output can be GLB (`-o`), PLY, OBJ, STL, PNG and JSON. `tuberosum generate --help` lists every option.

`harvest` prints the seed of every potato:

```text
$ tuberosum harvest -n 8 --detail 6
harvest of 8 potatoes drawn from the whole law (seed 0, T = ∞, level 6)
    #        seed  drawn from               skin        read back as               size (mm)          mass  embedding
    1  1484405855  flattened 납작형         yukon_gold  ✓ flattened 납작형          84 ×  72 ×  37   128 g  certified ✓
    2  1982462498  obovoid 거꿀달걀형       fingerling  → round 둥근형              72 ×  60 ×  53   127 g  certified ✓
    3  1570558271  tuberosed 혹형           fingerling  ✓ tuberosed 혹형           101 ×  65 ×  62   244 g  certified ✓
    4  1306511473  flattened 납작형         purple      ✓ flattened 납작형          82 ×  78 ×  43   140 g  certified ✓
    5   937182424  compressed 눌린형        sumi        ✓ compressed 눌린형         74 ×  85 ×  62   232 g  certified ✓
    6    80664346  fusiform 방추형          yukon_gold  ✓ fusiform 방추형          118 ×  51 ×  41    98 g  certified ✓
    7  1308860612  digitate 손가락형        red         ✓ digitate 손가락형        111 ×  80 ×  64   260 g  certified ✓
    8   684899372  spiral 나선형            purple      ✓ spiral 나선형             93 ×  61 ×  38    79 g  certified ✓
  read back as drawn: 7/8, classes drawn: 7 of 17, all certified: True
done in 61s; wrote harvest.png
```

`read back as` is the shape class read from the surface alone, and `→` marks a row where it differs from the class that was sampled. The same seed always gives the same potato, so you can regrow one you like on its own. Potato 8 above (spiral, purple):

```bash
tuberosum generate --random --temperature inf --detail 6 --seed 684899372
```

If you get a weird-looking potato, please open an issue with the command and the seed.

## How it works

### Shape formula

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x$$

A point $u$ on the unit sphere is first mapped onto a superquadric $|x|^p+y^2+z^2\le1$, giving $(x,y,z)$. $x$ runs along the length of the potato, and $y,z$ are spread over the cross-section at that point of the center axis $\gamma$. The cross-section is $W$ wide and $T$ thick, scaled by an outline function $\hat m(x)$. The outline uses the coefficients of the Legendre polynomials $P_1,P_2,P_3$ for egg, spindle and club shapes, with one more factor for constrictions. The axis is found by solving the Bishop frame equations for a given curvature and bending direction, so sickle-shaped and corkscrew potatoes come out of the same formula.

The 14 parameters are length, width, thickness, bluntness of the ends, three outline coefficients, the number and depth of constrictions, four for how the axis bends, and the twist of the cross-section. Varying only these gives all 17 tuber shapes in the International Potato Center (CIP) descriptors.

| compressed | round | ovoid | obovoid | elliptic | oblong |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130"> | <img src="docs/img/shapes/round.jpg" width="130"> | <img src="docs/img/shapes/ovoid.jpg" width="130"> | <img src="docs/img/shapes/obovoid.jpg" width="130"> | <img src="docs/img/shapes/elliptic.jpg" width="130"> | <img src="docs/img/shapes/oblong.jpg" width="130"> |

| long_oblong | elongated | flattened | clavate | reniform | fusiform |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/long_oblong.jpg" width="130"> | <img src="docs/img/shapes/elongated.jpg" width="130"> | <img src="docs/img/shapes/flattened.jpg" width="130"> | <img src="docs/img/shapes/clavate.jpg" width="130"> | <img src="docs/img/shapes/reniform.jpg" width="130"> | <img src="docs/img/shapes/fusiform.jpg" width="130"> |

| falcate | spiral | digitate | concertina | tuberosed |
|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/falcate.jpg" width="130"> | <img src="docs/img/shapes/spiral.jpg" width="130"> | <img src="docs/img/shapes/digitate.jpg" width="130"> | <img src="docs/img/shapes/concertina.jpg" width="130"> | <img src="docs/img/shapes/tuberosed.jpg" width="130"> |

Each image is a potato sampled from that shape's distribution, labelled by classifying the surface alone (`examples/atlas.py`).

To keep the surface from intersecting itself, there are conditions on the axis curvature $\kappa$ and the cross-section radius $r$. With $\kappa r<1$ it can't fold locally. If the overall bend $\beta$ and the bend $\sigma$ that grows toward the tip satisfy $\beta+\sigma\le\pi/2$ and $(\beta+2\sigma)W/2L<1$, it can't intersect globally either ([proof](docs/MATH.md#13-매장-정리)). Shapes outside that range are checked by splitting the body into 256 cells and testing every pair. If that fails, the axis is straightened a little at a time until it passes.

### Random sampling

Each shape class has a mean parameter vector $\theta_c$, and actual potatoes are sampled around it. Lengths and ratios are perturbed log-normally. The weights $\pi_c$ that mix the 17 classes are set so that common shapes show up more often. There's no measured data behind them, so they're just my guesses.

$$\mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

$\Pi$ straightens the axis until the intersection check passes. `--temperature` sets $T$: at 1 you get the original weights, at `inf` all 17 classes are equally likely. The entropy of the class distribution increases monotonically with $T$ (MATH.md §1.8).

Two more things make potatoes of the same shape differ from each other. A Gaussian random sphere built from spherical harmonics $l=3,\dots,6$ multiplies the radius, and the whole body gets pushed a little along a random RKHS vector field in $\mathbb R^3$. The flow is a diffeomorphism, so the surface can't tear or self-intersect.

To check that the distribution behaves, I classified samples again from the surface alone. With 16 samples per class (240 in total), 226 (94%) got the right name, and almost all of the misses were between neighbouring shapes whose length/width ranges touch. Digitate and tuberosed are classified by counting knobs, so they were left out of this test.

### Surface detail

Once the shape is fixed, everything else is computed on that surface.

- Bumps: a Matérn field from solving the SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$ on the surface, added along the normal. The displacement is clamped so it never goes past the focal surface, which keeps the surface from folding.
- Eyes: a potato is a tuber (a swollen stem), so its eyes follow a golden-angle (137.5°) spiral the way leaves do. Each eye gets geodesic polar coordinates (a log map), which are used to carve the pit.
- Knobs and fingers: grown by the flow of a vector field that is nonzero only near an eye.
- Skin: the russet net pattern comes from a Poisson process with more cracks where the surface stretched more, and its Voronoi diagram. Lenticels are blue-noise points.
- Texture coordinates: from a conformal map of the potato onto the sphere.

Differential operators on the surface are computed on an intrinsic Delaunay triangulation, so cotangent weights stay non-negative even where long potatoes stretch the mesh.

### Checks

Generating a potato prints a log like this. Values that should be integers or $4\pi$ have to match up to rounding, otherwise it's a bug.

```text
$ tuberosum generate --variety russet --seed 7
growing a russet potato (seed 7, level 7) …
  macro: shape formula         0.49s
  macro: RKHS diffeomorphism   1.63s
  relief: SPDE Matérn          0.81s
  eyes: phyllotaxis            0.01s
  secondary growth: flows      0.10s
  operators: heat + charts     1.21s
  eyes: log-map relief         1.04s
  skin: fracture net + micro   2.41s
  skin: lenticels              0.15s
  skin: colour                 1.38s
  geodesics: heat method       0.90s
  uniformisation: cMCF         0.91s
  analysis: index theorems     0.17s
done in 11.2s
  variety russet, seed 7: 114 × 66 × 59 mm, 241 cm³ ≈ 260 g, sphericity 0.897
  mesh: 163,842 vertices, 327,680 faces, χ = 2
  shape: L = 111 mm, W/L = 0.61, T/W = 0.82, p = 3.19, ε = +0.11, ζ = +0.07, χ = +0.01, β = +0.15, twist = -0.06
         read back as 'oblong' (장타원형), axis length / width = 1.63
  eyes: 15 on a 137.508° spiral; knobs 0, fingers 0
  theorems checked on this potato:
    Embedding      shape formula: max κr = 0.05 < 1, ∫κ = 0.15 ≤ π/2, pairwise certificate holds ✓
    Gauss–Bonnet   Σ angle defects = 12.5663706143  (4π = 12.5663706144) ✓
    Max principle  11,533 edges with cot α + cot β < 0 → intrinsic Delaunay (11,533 flips): min weight 2.4e-05 ≥ 0 ✓
    Immersion      relief X + h n: min (1 + h κᵢ) = 0.91 > 0 (saturated by ≤ 0.02 mm) ✓
    Holonomy       Σ_f K_f = 12.5663706144  (2πχ) ✓
    Poincaré–Hopf  axial field: Σ ind = 2 = χ(S²)  [+1×2] ✓
    Banchoff       lump field: 23 extrema − 21 saddles = 2 ✓
    Uniformisation conformal map to S²: mean dilatation K = 1.152 (naive parametrisation 1.650), flipped faces 0 ✓
    Willmore       body W/4π = 1.3173 ≥ 1 (= 1 only for round spheres) ✓
wrote potato.glb
```

### Morphing

<p align="center"><img src="docs/img/morph.gif" width="480" alt="Morphing between eight randomly sampled potatoes"></p>

When interpolating between two potatoes, lengths and ratios move on a log scale and the bending direction takes the shorter arc around the circle. The number of constrictions is an integer, so it only switches at the moment their depth is zero.

Random spheres are interpolated as $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$. Plain linear interpolation would halve the variance halfway through and make the potato visibly smoother. This way every frame follows the same distribution. There's no guarantee that the path between two valid shapes stays valid (1 in 1200 failed), so every frame is checked again. All 232 frames of the GIF above passed.

## Visualizations

`--view NAME` saves an extra image next to the `--png` file, with one field drawn on the potato.

| conformal | umbilics | logmap | geodesic |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_conformal.jpg" width="200"> | <img src="docs/img/russet_umbilics.jpg" width="200"> | <img src="docs/img/russet_logmap.jpg" width="200"> | <img src="docs/img/russet_geodesic.jpg" width="200"> |

| morse | gauss | phyllotaxis | fracture |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_morse.jpg" width="200"> | <img src="docs/img/russet_gauss.jpg" width="200"> | <img src="docs/img/russet_phyllotaxis.jpg" width="200"> | <img src="docs/img/russet_fracture.jpg" width="200"> |

- `conformal`: grid of the conformal map (squares change size but stay square)
- `umbilics`: lines of curvature and umbilic points (their indices sum to 2)
- `logmap`: geodesic polar coordinates around each eye
- `geodesic`: geodesic distance from the top eye, and geodesics from the other eyes to it
- `morse`: contours of knob height and the critical points (maxima + minima - saddles = 2)
- `gauss`: Gaussian curvature and the curves where it is zero
- `phyllotaxis`: the golden-angle spiral through the eyes
- `fracture`: how much the surface stretched, and the cracks that came from it

## Code layout

```text
src/tuberosum/
  morphospace.py    shape formula, intersection check, distributions, the 17 CIP shapes, classification
  random_fields.py  spherical harmonics, Gaussian random spheres, SPDE on the surface
  flow.py           RKHS flow, knobs and fingers
  mesh.py           icosahedral meshes and their hierarchy
  dec.py            cotangent Laplacian, heat method distance, principal curvatures
  intrinsic.py      intrinsic Delaunay triangulation
  connection.py     discrete connection, vector heat method, log map, umbilics
  skin.py           cracks, lenticels, colour
  conformal.py      conformal map to the sphere, textures
  varieties.py      cultivar presets
  potato.py         the whole pipeline
  harvest.py        sampling many potatoes and laying them out
  viz.py            visualizations
  render.py         numpy renderer
  export.py         GLB, PLY, OBJ, STL export
  cli.py            command line
examples/           scripts that make the images in the README and docs
docs/MATH.md        the math
```

## Tests

```bash
pytest
```

There are 125 tests and a full run takes a few minutes. Most of them check the properties above directly: that a straight potato is exactly $L$ long and $W$ wide, that the intersection check catches a surface built to intersect itself, that a triaxial ellipsoid has exactly 4 umbilics, and so on.

## Known issues

- The intersection check works on mesh vertices. Triangles between vertices are not checked separately.
- The no-folding guarantee only covers the large-scale bumps. Eyes, cracks and fine bumps rely on their displacement being much smaller than the radius of curvature.
- The rules for naming shapes are my own. The CIP descriptors only define the shapes with drawings.
- On elongated cultivars the mesh triangles get stretched about 3x, and a few very narrow eyes show faint streaks.
- Cultivar presets and class weights are not measured values.

The errors are described in more detail in [MATH.md §11](docs/MATH.md#11-한계).

## References

The full list is in [MATH.md](docs/MATH.md#참고문헌). The ones I relied on most:

- Gómez, R. (2006). *Guía para las caracterizaciones morfológicas básicas en colecciones de germoplasma de papa*. Centro Internacional de la Papa.
- Muinonen, K., Nousiainen, T., Fast, P., Lumme, K., Peltoniemi, J. I. (1996). Light scattering by Gaussian random particles. *JQSRT* 55(5).
- Lindgren, F., Rue, H., Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: the SPDE approach. *J. R. Stat. Soc. B* 73(4).
- Bobenko, A. I., Springborn, B. A. (2007). A discrete Laplace-Beltrami operator for simplicial surfaces. *Discrete Comput. Geom.* 38(4).
- Crane, K., Weischedel, C., Wardetzky, M. (2013). Geodesics in heat. *ACM TOG* 32(5).
- Sharp, N., Soliman, Y., Crane, K. (2019). Navigating intrinsic triangulations. *ACM TOG* 38(4).
- Sharp, N., Soliman, Y., Crane, K. (2019). The Vector Heat Method. *ACM TOG* 38(3).
- Kazhdan, M., Solomon, J., Ben-Chen, M. (2012). Can mean-curvature flow be modified to be non-singular? *Computer Graphics Forum* 31(5).
- Vogel, H. (1979). A better way to construct the sunflower head. *Math. Biosciences* 44.

## License

MIT

To cite it in a paper, use "Cite this repository" on the right side of the repository page.
