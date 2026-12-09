<p align="center">
  <img src="docs/img/harvest.jpg" width="100%" alt="40 potatoes generated with potato-launcher harvest -n 40 --seed 0; all 17 CIP tuber shapes are among them">
</p>

<h1 align="center">Potato launcher</h1>

<p align="center">
  <b>Potatoes made with math</b><br>
  A Python library that generates a different 3D potato every time, from one shape formula and a probability distribution over its parameters
</p>

<p align="center">
  <img alt="python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776ab?logo=python&logoColor=white">
  <img alt="dependencies: numpy, scipy" src="https://img.shields.io/badge/dependencies-numpy%20%C2%B7%20scipy-4d77cf">
  <a href="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml/badge.svg"></a>
  <img alt="17 CIP shapes" src="https://img.shields.io/badge/CIP%20shapes-17-c8a165">
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-blue"></a>
</p>

<p align="center">
  <a href="https://devscarycat.github.io/potato-launcher/"><b>Live demo</b></a> (Korean) ·
  <a href="docs/MATH.md"><b>Math notes</b></a> (Korean) ·
  <a href="#quick-start"><b>Quick start</b></a> ·
  <a href="README.md"><b>한국어</b></a> ·
  <a href="README.ja.md"><b>日本語</b></a>
</p>

<p align="center"><sub>Above: 40 potatoes from <code>potato-launcher harvest -n 40 --seed 0</code>. Shape, cultivar and size were all left to the sampler, and all 40 passed the self-intersection check.</sub></p>

---

The shape of a potato is described by one formula. Start from an ordinary potato shape $\theta_0$, change the parameters θ, and the same formula gives all 17 tuber shapes used by the International Potato Center (CIP). θ is sampled from a probability distribution, so you get a different potato every time without specifying anything.

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x,\quad \tau(x)=\tfrac{\Delta\tau}2\,x$$

- A potato is an embedding of the sphere $S^2$ in $\mathbb R^3$ plus a set of fields on that surface. The bumps, eyes, knobs, skin cracks and lenticels are each defined by a formula.
- There's a proof of a condition under which the surface can't intersect itself (the embedding theorem), and every potato is checked against it. If the check fails, the axis is straightened a little at a time until it passes.
- Cultivars and shape classes are probability distributions over θ, and a temperature $T$ controls the class weights $\pi_c^{1/T}$. Each generated surface is classified again from its geometry alone, to see whether the intended shape actually came out.
- Gauss-Bonnet, Poincaré-Hopf, Banchoff and Willmore are checked on the mesh of every potato.
- The only dependencies are `numpy` and `scipy`. The renderer is plain numpy too.

You can try it without installing anything: the [live demo](https://devscarycat.github.io/potato-launcher/) (in Korean) lets you change θ and peel the potato. The shape formula and the peeling are ported to JavaScript and computed in the browser.

## Morphing

<p align="center">
  <img src="docs/img/morph.gif" width="520" alt="Morphing between eight randomly sampled potatoes with the same formula">
</p>

Eight randomly sampled potatoes, interpolated with the same formula.

- θ is interpolated linearly in coordinates that suit each parameter. Lengths and ratios move on a log scale, and the bending direction follows the shorter arc of the circle. The number of constrictions is an integer, so it only switches at the moment their depth is zero, which keeps the surface from jumping.
- Random spheres are interpolated along a great circle, $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$. Since $\cos^2+\sin^2=1$, the irregularity of every frame has the same distribution. Linear interpolation would halve the variance at the midpoint and make the potato smoother.
- Two θ that each pass the check don't guarantee that everything between them passes (1 in 1200 failed), so every frame is checked again. All 232 frames in the GIF above passed.
- The camera is fixed, so the sizes are to scale. Details are in [MATH.md §1.8](docs/MATH.md#18-랜덤-생성과-모핑).

## Peeling

<p align="center">
  <img src="docs/img/peel.jpg" width="640" alt="A russet potato being peeled from the apical end in one 15 mm strip. The peel on the floor first coils, then straightens">
</p>

```bash
potato-launcher peel --seed 7 --width 15 --depth 1 --png peel.png
```

Peel the potato from the apical eye in one strip of width $w$ and thickness $h$, and compute the flesh you lose, the length and flat shape of the strip, and how many strips you need. The live demo runs the same computation while you move the sliders.

- The flesh lost is Steiner's formula $V(h)=A\,h-M\,h^2+\tfrac{4\pi}{3}h^3$. The $4\pi$ in the last term comes from Gauss–Bonnet, so it is the same for every shape. Peeling russet seed 7 at 1 mm loses 20.2 cm³ (8.4 %), 11 % more than a ball of the same volume.
- The blade follows $d/w-\psi/2\pi\in\mathbb Z$, where $d$ is the geodesic distance from the apical eye and $\psi$ winds once around each end. Neighbouring turns are about $w$ apart everywhere, so the strip is about $A/w$ long (1.38 m, against $A/w$ = 1.39 m).
- Laid flat, the peel turns by $2\pi-\int_D K\,dA$ per turn, where $D$ is the part already peeled. So it first coils, straightens at the waist where $D$ holds $2\pi$ of curvature, and then coils the other way.
- The number of strips is the number of maxima of the geodesic distance (Morse theory). Bumps narrower than $w$ are filtered out by persistence.

Details are in [MATH.md §10](docs/MATH.md#10-필러로-깎기).

## Random generation

```bash
potato-launcher generate --random --seed 7 --png potato.png           # random shape, individual and cultivar
potato-launcher harvest -n 24 --png harvest.png --json harvest.json   # generate 24 and lay them out in one image
```

```text
$ potato-launcher harvest -n 8 --detail 6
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
```

- `--temperature T` sets the class weights to $\pi_c^{1/T}$.
  - `1`: the original weights, so common shapes show up often (default for `generate --random`).
  - `inf`: all 17 classes are equally likely (default for `harvest`).
  - The entropy of the class distribution goes up with $T$ (MATH.md §1.8).
- Any seed in the table regrows that potato. For example, `potato-launcher generate --random --temperature inf --detail 6 --seed 684899372` gives potato 8 again (spiral, purple, 93 × 61 × 38 mm, 79 g).
- `→` marks a potato that was classified differently from the class it was sampled from. These are almost always neighbouring shapes whose length/width ranges touch.

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.harvest import harvest, lay_out

pot = generate(PotatoParams.random(seed=7))        # one sample from the mixture μ
pot.params.shape_class, pot.stats["shape_class"]    # class it was sampled from, class read from the surface

pots = harvest(12, seed=0)                          # T = ∞: every class equally likely
table = lay_out([p.tuber for p in pots])            # resting poses, laid out without overlapping
```

## Cultivar presets

<p align="center">
  <img src="docs/img/russet.jpg" width="32%" alt="russet potato">
  <img src="docs/img/yukon_gold.jpg" width="32%" alt="Yukon Gold potato">
  <img src="docs/img/red.jpg" width="32%" alt="red potato">
  <br>
  <img src="docs/img/purple.jpg" width="32%" alt="purple potato">
  <img src="docs/img/fingerling.jpg" width="32%" alt="fingerling potato">
  <img src="docs/img/sumi.jpg" width="32%" alt="Sumi potato">
</p>
<p align="center"><sub>russet, Yukon Gold, red, purple, fingerling, Sumi (수미, the most widely grown potato in Korea). All rendered with the software renderer in this repo.</sub></p>

## Shape formula and the 17 CIP shapes

| Symbol | `Shape` field | Meaning |
|---|---|---|
| $L,\ W/L,\ T/W$ | `length`, `width_ratio`, `flatness` | axis length, width ratio, thickness/width ratio of the cross-section |
| $p$ | `bluntness` | how blunt the ends are: the exponent of the superquadric $\lvert x\rvert^p+y^2+z^2\le1$ |
| $\varepsilon,\ \zeta,\ \chi$ | `egg`, `spindle`, `club` | Legendre coefficients of the outline (egg, spindle, club) |
| $k,\ \delta$ | `necks`, `neck_depth` | number and depth of constrictions |
| $\beta,\ \sigma$ | `bend`, `sickle` | uniform bend of the whole axis, and bend that increases toward the tip |
| $\omega,\ \psi_0,\ \Delta\tau$ | `coil`, `plane`, `twist` | rotation of the bending plane along the axis and its starting direction, twist of the cross-section |

- The axis $\gamma$ comes from solving the Bishop frame equations $\gamma'=T,\ T'=\kappa_1N_1+\kappa_2N_2$.
  - The curvature is $\kappa=(\beta+\sigma(1+\hat s))/L$ and the bending direction is $\psi=\psi_0+\tfrac12\omega\hat s$.
  - The integration is exact, using Rodrigues' formula in SE(3).
- $\hat m$ is the Legendre outline $e^{\varepsilon P_1+\zeta P_2+\chi P_3}$ times a constriction factor, normalised. With a straight axis, the width and length are exactly $W$ and $L$.
- Self-intersection conditions ([MATH.md §1.3](docs/MATH.md#13-매장-정리))
  - If $\kappa r<1$, the surface can't fold locally (an immersion).
  - If $\beta+\sigma\le\pi/2$ and $(\beta+2\sigma)W/2L<1$, the whole surface can't intersect itself.
  - Any other θ is checked by splitting the body into 256 cells and testing every pair.

| | | | | | |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130" alt="compressed"><br><sub>compressed</sub> | <img src="docs/img/shapes/round.jpg" width="130" alt="round"><br><sub>round</sub> | <img src="docs/img/shapes/ovoid.jpg" width="130" alt="ovoid"><br><sub>ovoid</sub> | <img src="docs/img/shapes/obovoid.jpg" width="130" alt="obovoid"><br><sub>obovoid</sub> | <img src="docs/img/shapes/elliptic.jpg" width="130" alt="elliptic"><br><sub>elliptic</sub> | <img src="docs/img/shapes/oblong.jpg" width="130" alt="oblong"><br><sub>oblong</sub> |
| <img src="docs/img/shapes/long_oblong.jpg" width="130" alt="long-oblong"><br><sub>long-oblong</sub> | <img src="docs/img/shapes/elongated.jpg" width="130" alt="elongated"><br><sub>elongated</sub> | <img src="docs/img/shapes/flattened.jpg" width="130" alt="flattened"><br><sub>flattened</sub> | <img src="docs/img/shapes/clavate.jpg" width="130" alt="clavate"><br><sub>clavate</sub> | <img src="docs/img/shapes/reniform.jpg" width="130" alt="reniform"><br><sub>reniform</sub> | <img src="docs/img/shapes/fusiform.jpg" width="130" alt="fusiform"><br><sub>fusiform</sub> |
| <img src="docs/img/shapes/falcate.jpg" width="130" alt="falcate"><br><sub>falcate</sub> | <img src="docs/img/shapes/spiral.jpg" width="130" alt="spiral"><br><sub>spiral</sub> | <img src="docs/img/shapes/digitate.jpg" width="130" alt="digitate"><br><sub>digitate</sub> | <img src="docs/img/shapes/concertina.jpg" width="130" alt="concertina"><br><sub>concertina</sub> | <img src="docs/img/shapes/tuberosed.jpg" width="130" alt="tuberosed"><br><sub>tuberosed</sub> | |

<p align="center"><sub>The 17 CIP tuber shapes (Gómez 2006). Each one is sampled from its class's distribution, and each label comes from classifying the surface alone (<code>examples/atlas.py</code>).</sub></p>

θ is sampled from

$$\theta\sim\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

- $\mathcal N_{\rm nat}$ is Gaussian noise added in each parameter's own coordinates, so lengths and ratios are log-normal.
- $\Pi$ straightens only the axis until the self-intersection check passes.
- $\mu_1$ is the mixture of the shape classes.
- Two more things add per-potato irregularity:
  - a Gaussian random sphere made from spherical harmonics $l=3,\dots,6$ ($l=2$ is left out because it overlaps with the width and thickness in θ);
  - the flow of an RKHS vector field (a diffeomorphism of $\mathbb R^3$).
- Classifying the surfaces alone, 226 of 240 potatoes (94%, 16 per class) get the class they were sampled from (`examples/atlas.py`).
  - Digitate and tuberosed are classified by counting secondary growths (knobs and fingers), so they were left out of this test.
  - All of the unusual shapes were right. Most mistakes were between ordinary shapes whose length/width or egg ranges are next to each other.

## Quick start

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

```bash
potato-launcher generate --random --seed 7 --png potato.png       # one random potato
potato-launcher harvest -n 24 --png harvest.png                    # 24 of them
potato-launcher peel --seed 7 --png peel.png                       # peel it
potato-launcher generate --variety russet --seed 7 -o russet.glb --png russet.png --view conformal --view umbilics
```

Generating a potato prints a report like this one (russet, seed 7, level-7 mesh):

```text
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
```

From Python:

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.morphospace import SHAPES, Shape, embed, interpolate

pot = generate(PotatoParams.preset("sumi", shape="spiral", seed=3))
pot.stats["shape_class"]          # 'spiral'
pot.stats["embedding_certified"]  # True
pot.shape["theta"]                # θ of this potato

kidney = Shape(length=100, width_ratio=0.5, bend=1.5)              # a shape from the formula alone
halfway = interpolate(SHAPES["round"], SHAPES["falcate"], 0.5)     # halfway between two shapes
```

| Command | What it does |
|---|---|
| `potato-launcher generate --random [--temperature T]` | random shape, individual and cultivar (seeded by `--seed`) |
| `potato-launcher harvest -n N [--temperature T] [--columns C]` | generate N potatoes, lay them out in their resting poses, print a table |
| `potato-launcher shapes` | θ and the self-intersection check for the 17 CIP shapes |
| `potato-launcher varieties` | cultivar presets: `russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi` |
| `potato-launcher views` | list the 8 visualizations |
| `potato-launcher peel [--width w] [--depth h]` | peel with a peeler: flesh lost, length and flat shape of the strip, strips needed (`--png`, `--svg`, `--json`; default mesh level 6) |
| `--shape NAME`, `--variation v` | use a CIP shape as the mean; spread of the distribution (0 gives the mean shape exactly) |
| `--detail 6` | quick preview mesh (default 7: 163,842 vertices) |
| `--knobbiness`, `--fingers`, `--dirt`, `--greening`, `--russet-model fracture\|turing` | override preset values |
| `-o x.glb`, `--ply`, `--obj`, `--stl`, `--json` | glTF 2.0 (with conformal UVs), PLY, OBJ, STL for 3D printing, statistics as JSON |
| `--bake-texture`, `--texture img.jpg` | bake the procedural skin into a texture, or map a photo of a real potato using the conformal coordinates |

## Methods

| Part | Method | [MATH.md](docs/MATH.md) |
|---|---|---|
| Shape | shape formula $X_\theta$: superquadric cross-section coordinates, a Legendre outline, an axis bent and coiled by the Bishop frame equations (Rodrigues integration in SE(3)) | §1.1–1.2 |
| No self-intersection | embedding theorem: $\kappa r<1$ plus a ball test or local test for every pair of cells; a 256-cell check that adapts tube thickness (Litherland et al. 1999; Gonzalez–Maddocks 1999) to the body | §1.3 |
| Individual variation | Gaussian random sphere (log-normal spherical harmonic series, $l\ge3$; Muinonen 1996) and the flow of a Gaussian-kernel RKHS vector field; each RK4 step is injective for $h\Lambda\le\frac14$ | §1.4–1.5 |
| Cultivars and shape classes | probability distributions on Θ, projection onto the set that passes the check, a mixture; rules for classifying the surface (bend measured by the inscribed angle, non-planarity) | §1.6–1.7 |
| Random generation and morphing | tempered weights $\pi_c^{1/T}$ (a Gibbs family, entropy increasing in $T$), linear interpolation in parameter coordinates and Gaussian fields on great circles (distribution preserved), a check on every frame, coupon collector expectations | §1.8 |
| Differential operators on the surface | intrinsic Delaunay triangulation (Bobenko–Springborn 2007) with signposts (Sharp–Soliman–Crane 2019); cotangent weights stay non-negative on stretched meshes, so the heat kernel is positive (discrete maximum principle) | §0.1 |
| Surface bumps | Matérn fields from the SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$ solved on the potato's own surface (Lindgren–Rue–Lindström 2011, ν = 3); normal displacement capped below the focal surface so it stays an immersion | §2 |
| Eye positions | the golden-angle (137.508°) phyllotaxis spiral of the stem, through Archimedes' hat-box map (area preserving) | §3 |
| Eye shape | pits and brows in geodesic polar coordinates from the discrete Levi-Civita connection and the vector heat method's log map (Sharp–Soliman–Crane 2019), computed on a local level-7 patch per eye | §4 |
| Knobs and fingers | flows of compactly supported Wendland growth fields; a finger is a knob that grows at its tip; added volume computed with Reynolds' transport theorem | §5 |
| Skin cracks | an inhomogeneous Poisson process (Lewis–Shedler thinning) with areal strain as intensity, and its Voronoi network | §6.1 |
| Lenticels | blue-noise points from Yuksel's sample elimination | §6.2 |
| Texture coordinates | conformal map from conformalized mean curvature flow with Möbius (Douady–Earle) normalisation; Mercator isothermal coordinates | §7 |
| Resting pose | the face of the convex hull with the lowest centre of mass, proved to be a stable equilibrium | §8 |
| Peeling | Steiner's formula $V(h)=Ah-Mh^2+\tfrac{4\pi}3h^3$, a spiral $d/w-\psi/2\pi\in\mathbb Z$ built from the geodesic distance, the flat peel from the geodesic curvature and Gauss–Bonnet, maxima counted by persistence (Morse theory) | §10 |

Expensive fields are solved on levels 5–6 of the icosahedral mesh and interpolated up to level 7. The levels are nested, so a piecewise-linear function on level 5 is exactly the same function on level 7 (§0).

## Theorems checked during generation

| Theorem | Discrete version | Status |
|---|---|---|
| Embedding | the surface of the shape formula doesn't intersect itself: $\kappa r<1$, a ball test or local test for every pair of cells | 256-cell check; on failure the axis is straightened until it passes |
| Euler characteristic | $V-E+F=2$ | exact |
| Gauss-Bonnet (Descartes) | $\sum_i(2\pi-\Theta_i)=4\pi$ | exact (error $\sim10^{-11}$) |
| Discrete maximum principle | intrinsic Delaunay cotangent weights $\ge0$, so $(M+tL)^{-1}\ge0$ | checked |
| Immersion | relief displacement $X+hn$ with $1+h\kappa_i\ge\tfrac12>0$ (never past the focal surface) | guaranteed by construction, checked |
| Holonomy | face holonomies of the discrete connection sum to $\sum_fK_f=4\pi$ | exact |
| Poincaré-Hopf | face indices of vector and n-direction fields sum to $\chi=2$ | exact, integer (in $\tfrac1n\mathbb Z$ for n-direction fields) |
| Banchoff's critical point theorem | maxima + minima − saddles $=2$ for a piecewise-linear function | exact, integer |
| Willmore inequality | $W/4\pi\ge1$, with equality only for a round sphere | smooth theorem; the discrete $W$ is an approximation |
| Injectivity | no flipped faces in the conformal map | checked |
| Resting pose | the centre of mass projected to the floor lies inside the face touching the floor | proved (MATH.md §8), tested |

"Exact" means it holds up to floating-point rounding. Every value is stored in `Potato.stats`. The steps that involve approximation are listed with their errors in [MATH.md §12](docs/MATH.md#12-한계).

## Visualizations

`--view NAME` draws one field on the potato. Contours and grids are drawn from the per-pixel interpolated scalar field using screen-space gradients, so the line width is constant. Geodesics and streamlines are thin tubes built with rotation-minimizing frames.

| | |
|---|---|
| <img src="docs/img/russet_conformal.jpg" alt="conformal grid"> **conformal**: isothermal coordinates of the conformal map; squares change size but stay square | <img src="docs/img/russet_umbilics.jpg" alt="lines of curvature and umbilics"> **umbilics**: lines of curvature and umbilic points, the singularities of index $\pm\tfrac12$ of a line field, summing to 2 |
| <img src="docs/img/russet_logmap.jpg" alt="log map"> **logmap**: geodesic polar coordinates around each eye (vector heat method) | <img src="docs/img/russet_geodesic.jpg" alt="geodesic distance"> **geodesic**: heat method geodesic distance from the top eye, and the geodesic from each eye to it |
| <img src="docs/img/russet_morse.jpg" alt="Morse theory"> **morse**: contours of the knob field and its piecewise-linear critical points (Banchoff 1967) | <img src="docs/img/russet_gauss.jpg" alt="Gaussian curvature"> **gauss**: Gaussian curvature at the scale of the knobs, and the curves where it is zero (parabolic curves) |
| <img src="docs/img/russet_phyllotaxis.jpg" alt="phyllotaxis spiral"> **phyllotaxis**: the golden-angle spiral through the eyes | <img src="docs/img/russet_fracture.jpg" alt="cracks"> **fracture**: areal strain (log) and the Poisson-Voronoi crack network that comes from it |

## Code structure

| Module | Contents |
|---|---|
| `morphospace.py` | shape formula $X_\theta$, Bishop axis and SE(3) integration, self-intersection check, distributions, projection, mixture and temperature, interpolation between shapes, the 17 CIP shapes, classification |
| `harvest.py` | sample n potatoes from the full distribution (`harvest`), lay them out in their resting poses (`lay_out`) |
| `mesh.py` | mesh data structure, icosahedral hierarchy and interpolation operators, normals and areas |
| `dec.py` | cotangent Laplacian, mass matrix, angle defects, heat method distance, principal curvatures (Rusinkiewicz 2004) |
| `intrinsic.py` | intrinsic Delaunay flips, signposts, intrinsic operators, log map on local patches with boundary |
| `connection.py` | discrete Levi-Civita connection, n-direction connection Laplacian, vector heat method, log map, face indices, curvature lines and umbilics, Banchoff indices |
| `random_fields.py` | spherical harmonics, unit-variance isotropic fields and Gaussian random spheres, the distribution-preserving great circle, SPDE Matérn fields |
| `shape.py`, `flow.py` | superellipsoid radius, Wendland kernels, admissible offsets / RKHS flow, Wendland growth fields |
| `skin.py`, `curves.py` | crack network, lenticels, colour / rotation-minimizing frames and tube meshes |
| `conformal.py`, `web.py` | conformal map, quasiconformal dilatation, texture baking, web assets |
| `potato.py`, `varieties.py` | the whole pipeline (including `PotatoParams.random`) and the cultivar presets |
| `peel.py` | peeling: Steiner volume, spiral extraction, geodesic curvature and development, maxima by persistence |
| `render.py`, `viz.py`, `export.py` | numpy software renderer (shadow map, AO, math overlays), visualizations, glTF/PLY/OBJ/STL export |

- `examples/gallery.py`: the cultivar images above and the web assets (GLB, normalised JSON geometry, baked colour and object-space normal maps)
- `examples/atlas.py`: images of the 17 shapes, the modes of the shape formula, the mixture, and the confusion matrix of the classifier
- `examples/readme.py`: the top image and the morphing GIF in this README (needs ffmpeg)
- `site/index.html`: the demo page, with the shape formula, the self-intersection check and the peeling ported to JavaScript. The rendered pictures live on the `site-assets` branch, and GitHub Actions puts the two together on Pages.

## Tests

```bash
pytest
```

The 132 tests check the properties above directly. For example:

- a straight potato is exactly $W$ wide and $L$ long, and all 17 shapes pass the self-intersection check;
- the check catches deliberately built self-intersections;
- θ on the boundary times any random sphere still ends up passing after the axis is straightened, and the axis is straightened only as much as needed;
- the bend of a circular-arc axis is read exactly by the inscribed angle, and potatoes sampled from a class are classified back into it;
- raising the temperature raises the class entropy, and at $T=1$ Pearson's test on 600 samples doesn't reject the mixture weights;
- the great circle keeps the variance of the random sphere and linear interpolation doesn't; the surface stays continuous when the number of constrictions switches; every frame between two random potatoes passes the check;
- the Poincaré-Hopf sum of any n-direction field (n = 1…4) is χ;
- the Jacobian of the RKHS flow is positive, and the round trip back has an error below $10^{-6}$;
- a triaxial ellipsoid has exactly 4 umbilics, all of index +½, at the positions given by the closed form;
- on a deliberately bad triangulation of the sphere, intrinsic Delaunay removes every negative weight and cuts the heat method distance error from 53% to 0.9%;
- a resting potato's centre of mass projects inside the face touching the floor, and potatoes laid out together never overlap and all sit on the floor;
- Steiner's formula is exact on a ball, the one-strip spiral has constant width, and the flat peel turns by what Gauss–Bonnet predicts, turn by turn.

## Documentation

[docs/MATH.md](docs/MATH.md) (Korean) covers every step: its definition, how it is discretised, what properties hold and how they are checked. If the code and the notes disagree, that's a bug, so please open an issue. There are also some proofs:

- the embedding theorem, reading the bend by the inscribed angle, stability of the resting pose;
- the holonomy formula, the Delaunay maximum principle, the immersion condition for parallel surfaces;
- the RK4 injectivity condition, the divergence of Wendland fields, Mercator isothermal coordinates;
- entropy increasing with temperature, and the great circle preserving the distribution.

## Limitations

- The self-intersection check works on mesh vertices. Triangles between vertices aren't inflated and checked separately.
- The relief stage is guaranteed to stay an immersion, but the normal displacements of eyes, cracks and fine bumps rely on their amplitude being much smaller than the radius of curvature.
- The thresholds for classifying shapes are this project's own. The CIP descriptors only define the shapes with drawings, so ordinary shapes whose length/width ranges touch can be misclassified.
- On elongated cultivars, the triangles of the spherical parametrisation are stretched about 3x. Intrinsic Delaunay fixes the operators but doesn't add resolution, so very narrow features (a few fingerling eyes) keep faint streaks (MATH.md §12).
- The in-between frames of a morph are not samples from the distribution. They pass between two classes, so classifying them may give a neighbouring class.
- Peeling assumes the strip doesn't stretch. On twisted shapes such as spiral or falcate, the spacing between turns is uneven (MATH.md §12).
- The cultivar presets, class means and mixture weights were tuned by eye to resemble real cultivars and the CIP drawings. They are not measurements.

## Citation

To cite this project, use [CITATION.cff](CITATION.cff). The same information is under "Cite this repository" on the right side of the GitHub page.

## License

[MIT](LICENSE)
