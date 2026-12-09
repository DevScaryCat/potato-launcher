<p align="center">
  <img src="docs/img/harvest.jpg" width="100%" alt="potato-launcher harvest -n 40 --seed 0 で生成したジャガイモ 40 個。CIP の 17 形状がすべて入っている">
</p>

<h1 align="center">Potato launcher</h1>

<p align="center">
  <b>数学で作るジャガイモ</b><br>
  形の式ひとつとパラメータの確率分布から、毎回違うジャガイモの 3D モデルを生成する Python ライブラリ
</p>

<p align="center">
  <img alt="python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776ab?logo=python&logoColor=white">
  <img alt="dependencies: numpy, scipy" src="https://img.shields.io/badge/dependencies-numpy%20%C2%B7%20scipy-4d77cf">
  <a href="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml/badge.svg"></a>
  <img alt="17 CIP shapes" src="https://img.shields.io/badge/CIP%20shapes-17-c8a165">
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-blue"></a>
</p>

<p align="center">
  <a href="https://devscarycat.github.io/potato-launcher/"><b>ウェブデモ</b></a>（韓国語） ·
  <a href="docs/MATH.md"><b>数学ドキュメント</b></a>（韓国語） ·
  <a href="#クイックスタート"><b>クイックスタート</b></a> ·
  <a href="README.md"><b>한국어</b></a> ·
  <a href="README.en.md"><b>English</b></a>
</p>

<p align="center"><sub>上の画像は <code>potato-launcher harvest -n 40 --seed 0</code> で生成したジャガイモ 40 個です。形、品種、大きさは何も指定しておらず、40 個とも自己交差チェックを通っています。</sub></p>

---

ジャガイモの形をひとつの式で表します。よくあるジャガイモの形 $\theta_0$ からパラメータ θ を変えていくと、国際ポテトセンター（CIP）が使っている塊茎形状の分類 17 種類がすべて同じ式から出てきます。θ は確率分布からサンプリングするので、何も指定しなくても毎回違うジャガイモが生成されます。

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x,\quad \tau(x)=\tfrac{\Delta\tau}2\,x$$

- ジャガイモ 1 個は、球面 $S^2$ を $\mathbb R^3$ に埋め込んだ曲面と、その上で定義した場でできています。表面のでこぼこ、目、こぶ、皮の亀裂、皮目はそれぞれ式で定義しています。
- 式が作る曲面が自己交差しない条件（埋め込み定理）を証明してあり、ジャガイモを生成するたびにチェックしています。チェックに通らなければ、通るまで軸を少しずつまっすぐにします。
- 品種と形のクラスは θ の確率分布として定義していて、温度 $T$ でクラスの比率 $\pi_c^{1/T}$ を調整します。生成した曲面だけを見て形を判定し直し、狙った形が実際に出ているかを確かめています。
- ジャガイモを生成するたびに、ガウス・ボネ、ポアンカレ・ホップ、バンチョフ、ウィルモアの定理がそのメッシュで成り立っているかをチェックします。
- 依存ライブラリは `numpy` と `scipy` だけで、レンダラーも numpy で書いています。

インストールしなくても、[ウェブデモ](https://devscarycat.github.io/potato-launcher/)（韓国語）で θ を動かしたり、ジャガイモをピーラーでむいたりできます。形の式とむく計算を JavaScript に移して、ブラウザの中で計算しています。

## モーフィング

<p align="center">
  <img src="docs/img/morph.gif" width="520" alt="ランダムに選んだジャガイモ 8 個のあいだを同じ式で補間したアニメーション">
</p>

ランダムに選んだジャガイモ 8 個のあいだを、同じ式で補間したアニメーションです。

- θ はパラメータごとに合った座標で直線的に補間します。長さと比率は対数スケールで、曲がる向きは円周上の短いほうの弧に沿って動かします。くびれの数は整数なので深さが 0 になった瞬間に切り替え、曲面が途中で飛ばないようにしています。
- ランダム球面は大円に沿って $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$ で補間します。係数が $\cos^2+\sin^2=1$ を満たすので、どのフレームでも不規則さが同じ分布に従います。線形補間だと真ん中で分散が半分になり、ジャガイモがつるつるになってしまいます。
- 2 つの θ がそれぞれチェックを通っても、そのあいだの区間まで通るとは限らないので（1200 個中 1 個が失敗）、フレームごとにチェックし直しています。上の GIF の 232 フレームはすべて通りました。
- カメラは固定しているので、大きさの比は実際のとおりです。詳しくは [MATH.md §1.8](docs/MATH.md#18-랜덤-생성과-모핑) にあります。

## ピーラーでむく

<p align="center">
  <img src="docs/img/peel.jpg" width="640" alt="russet のジャガイモを頂部から幅 15 mm の帯でむいているところ。床に広げた皮は、はじめくるくる巻いて、やがてまっすぐになる">
</p>

```bash
potato-launcher peel --seed 7 --width 15 --depth 1 --png peel.png
```

ジャガイモを頂部の目から幅 $w$、厚さ $h$ の帯 1 本でむくとき、捨てる身の量、帯の長さと広げた形、必要な帯の本数を計算します。ウェブデモでは、同じ計算を値を変えながら見られます。

- 捨てる身はシュタイナーの公式 $V(h)=A\,h-M\,h^2+\tfrac{4\pi}{3}h^3$ で求めます。最後の項の $4\pi$ はガウス・ボネの定理から来るので、形によりません。russet seed 7 を 1 mm でむくと 20.2 cm³（8.4 %）を捨て、同じ体積の球より 11 % 多く捨てます。
- 刃の通り道は $d/w-\psi/2\pi\in\mathbb Z$ です。ここで $d$ は頂部から測った測地距離です。また $\psi$ は両端をそれぞれ 1 回まわる角です。隣り合う周の間隔がどこでも $w$ に近いので、帯の長さは $A/w$ とほぼ同じです（1.38 m と 1.39 m）。
- $D$ をもうむいた部分とすると、床に広げた皮は 1 周ごとに $2\pi-\int_D K\,dA$ だけ回ります。そのため、はじめはくるくる巻き、むいた部分に曲率が $2\pi$ 集まるくびれでまっすぐになり、そのあとは逆向きに巻きます。
- 帯が何本いるかは、測地距離の極大の数で決まります（モース理論）。幅が $w$ より小さいこぶは持続性で取り除きます。

詳しくは [MATH.md §10](docs/MATH.md#10-필러로-깎기) にあります。

## ランダム生成

```bash
potato-launcher generate --random --seed 7 --png potato.png           # 形、個体、品種をすべてランダムに
potato-launcher harvest -n 24 --png harvest.png --json harvest.json   # 24 個生成して 1 枚に並べる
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

- `--temperature T` で形のクラスの比率 $\pi_c^{1/T}$ を調整します。
  - `1`: 元の比率のままなので、よくある形がよく出ます（`generate --random` のデフォルト）。
  - `inf`: 17 種類が同じ確率で出ます（`harvest` のデフォルト）。
  - $T$ を上げるほど、クラス分布のエントロピーが大きくなります（MATH.md §1.8）。
- 表に出ているシードを使えば、同じジャガイモを作り直せます。たとえば `potato-launcher generate --random --temperature inf --detail 6 --seed 684899372` を実行すると、8 番のジャガイモ（らせん形、紫、93 × 61 × 38 mm、79 g）がそのまま出てきます。
- `→` は、サンプリングしたクラスと曲面から判定し直したクラスが違う行です。ほとんどは長さ/幅の範囲が接している隣どうしの形です。

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.harvest import harvest, lay_out

pot = generate(PotatoParams.random(seed=7))        # 混合分布 μ から 1 個サンプリング
pot.params.shape_class, pot.stats["shape_class"]    # サンプリングしたクラス、曲面から判定し直したクラス

pots = harvest(12, seed=0)                          # T = ∞: すべてのクラスが同じ確率
table = lay_out([p.tuber for p in pots])            # 床に置いた姿勢のまま、重ならないように並べる
```

## 品種プリセット

<p align="center">
  <img src="docs/img/russet.jpg" width="32%" alt="ラセット">
  <img src="docs/img/yukon_gold.jpg" width="32%" alt="ユーコンゴールド">
  <img src="docs/img/red.jpg" width="32%" alt="赤いジャガイモ">
  <br>
  <img src="docs/img/purple.jpg" width="32%" alt="紫のジャガイモ">
  <img src="docs/img/fingerling.jpg" width="32%" alt="フィンガリング">
  <img src="docs/img/sumi.jpg" width="32%" alt="スミ">
</p>
<p align="center"><sub>russet、Yukon Gold、red、purple、fingerling、Sumi（수미、韓国でいちばん多く作られている品種）。すべてこのリポジトリのソフトウェアレンダラーでレンダリングしました。</sub></p>

## 形の式と CIP の 17 形状

| 記号 | `Shape` のフィールド | 意味 |
|---|---|---|
| $L,\ W/L,\ T/W$ | `length`, `width_ratio`, `flatness` | 軸の長さ、幅の比、断面の厚さ/幅の比 |
| $p$ | `bluntness` | 両端の丸さ。superquadric $\lvert x\rvert^p+y^2+z^2\le1$ の指数 |
| $\varepsilon,\ \zeta,\ \chi$ | `egg`, `spindle`, `club` | 輪郭のルジャンドル係数（卵形、紡錘形、こん棒形） |
| $k,\ \delta$ | `necks`, `neck_depth` | くびれの数と深さ |
| $\beta,\ \sigma$ | `bend`, `sickle` | 軸全体の一様な曲がり、先端に向かって強くなる曲がり |
| $\omega,\ \psi_0,\ \Delta\tau$ | `coil`, `plane`, `twist` | 曲がる平面が軸に沿って回る量と最初の向き、断面のねじれ |

- 軸 $\gamma$ は Bishop フレームの方程式 $\gamma'=T,\ T'=\kappa_1N_1+\kappa_2N_2$ を解いて求めます。
  - 曲率は $\kappa=(\beta+\sigma(1+\hat s))/L$、曲がる向きは $\psi=\psi_0+\tfrac12\omega\hat s$ です。
  - 積分は SE(3) 上でロドリゲスの公式を使って厳密に計算します。
- $\hat m$ はルジャンドル輪郭 $e^{\varepsilon P_1+\zeta P_2+\chi P_3}$ にくびれを作る因子を掛けて正規化した関数です。軸がまっすぐなら、幅と長さはちょうど $W$ と $L$ になります。
- 自己交差の条件（[MATH.md §1.3](docs/MATH.md#13-매장-정리)）
  - $\kappa r<1$ なら局所的に折れ曲がりません（immersion）。
  - $\beta+\sigma\le\pi/2$ かつ $(\beta+2\sigma)W/2L<1$ なら、曲面全体として自己交差しません。
  - それ以外の θ は、胴体を 256 個のセルに分けてセルのペアごとにチェックします。

| | | | | | |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130" alt="扁球形"><br><sub>扁球形 compressed</sub> | <img src="docs/img/shapes/round.jpg" width="130" alt="球形"><br><sub>球形 round</sub> | <img src="docs/img/shapes/ovoid.jpg" width="130" alt="卵形"><br><sub>卵形 ovoid</sub> | <img src="docs/img/shapes/obovoid.jpg" width="130" alt="倒卵形"><br><sub>倒卵形 obovoid</sub> | <img src="docs/img/shapes/elliptic.jpg" width="130" alt="楕円形"><br><sub>楕円形 elliptic</sub> | <img src="docs/img/shapes/oblong.jpg" width="130" alt="長楕円形"><br><sub>長楕円形 oblong</sub> |
| <img src="docs/img/shapes/long_oblong.jpg" width="130" alt="狭長楕円形"><br><sub>狭長楕円形 long-oblong</sub> | <img src="docs/img/shapes/elongated.jpg" width="130" alt="細長形"><br><sub>細長形 elongated</sub> | <img src="docs/img/shapes/flattened.jpg" width="130" alt="扁平形"><br><sub>扁平形 flattened</sub> | <img src="docs/img/shapes/clavate.jpg" width="130" alt="こん棒形"><br><sub>こん棒形 clavate</sub> | <img src="docs/img/shapes/reniform.jpg" width="130" alt="腎臓形"><br><sub>腎臓形 reniform</sub> | <img src="docs/img/shapes/fusiform.jpg" width="130" alt="紡錘形"><br><sub>紡錘形 fusiform</sub> |
| <img src="docs/img/shapes/falcate.jpg" width="130" alt="鎌形"><br><sub>鎌形 falcate</sub> | <img src="docs/img/shapes/spiral.jpg" width="130" alt="らせん形"><br><sub>らせん形 spiral</sub> | <img src="docs/img/shapes/digitate.jpg" width="130" alt="指状"><br><sub>指状 digitate</sub> | <img src="docs/img/shapes/concertina.jpg" width="130" alt="蛇腹形"><br><sub>蛇腹形 concertina</sub> | <img src="docs/img/shapes/tuberosed.jpg" width="130" alt="こぶ状"><br><sub>こぶ状 tuberosed</sub> | |

<p align="center"><sub>CIP の塊茎形状 17 種類（Gómez 2006）。それぞれの形の分布からサンプリングしたジャガイモで、ラベルは曲面だけを見て判定し直した結果です（<code>examples/atlas.py</code>）。</sub></p>

θ は次の分布からサンプリングします。

$$\theta\sim\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

- $\mathcal N_{\rm nat}$ はパラメータごとの座標で足すガウスノイズで、長さと比率は対数正規分布に従います。
- $\Pi$ は交差チェックを通るまで軸だけをまっすぐにする射影です。
- $\mu_1$ は形のクラスの混合分布です。
- 個体ごとの不規則さは 2 つの方法で加えています。
  - 球面調和関数 $l=3,\dots,6$ で作ったガウシアンランダム球面。θ の幅や厚さと役割が重なる $l=2$ の項は外しました。
  - RKHS ベクトル場の流れ。これは $\mathbb R^3$ の微分同相写像です。
- 曲面だけを見て判定し直すと、クラスごとに 16 個、計 240 個のうち 226 個（94%）が元のクラスに分類されます（`examples/atlas.py`）。
  - 指状とこぶ状は二次成長（こぶ、指）の数で判定するので、この実験からは外しました。
  - 変わった形はすべて正解で、間違えたのはほとんどが長さ/幅や卵形係数の範囲が隣り合う普通の形どうしでした。

## クイックスタート

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

```bash
potato-launcher generate --random --seed 7 --png potato.png       # ランダムなジャガイモを 1 個
potato-launcher harvest -n 24 --png harvest.png                    # 24 個
potato-launcher peel --seed 7 --png peel.png                       # ピーラーでむく
potato-launcher generate --variety russet --seed 7 -o russet.glb --png russet.png --view conformal --view umbilics
```

ジャガイモを生成すると、次のようなレポートが出力されます（russet、シード 7、レベル 7 のメッシュ）。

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

Python からは次のように使います。

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.morphospace import SHAPES, Shape, embed, interpolate

pot = generate(PotatoParams.preset("sumi", shape="spiral", seed=3))
pot.stats["shape_class"]          # 'spiral'
pot.stats["embedding_certified"]  # True
pot.shape["theta"]                # このジャガイモの θ

kidney = Shape(length=100, width_ratio=0.5, bend=1.5)              # 式だけで形を定義
halfway = interpolate(SHAPES["round"], SHAPES["falcate"], 0.5)     # 2 つの形の中間
```

| コマンド | 説明 |
|---|---|
| `potato-launcher generate --random [--temperature T]` | 形、個体、品種をすべてランダムに生成（シードは `--seed`） |
| `potato-launcher harvest -n N [--temperature T] [--columns C]` | N 個生成し、床に置いた姿勢で並べた画像と表を出力 |
| `potato-launcher shapes` | CIP の 17 形状の θ と交差チェックの結果 |
| `potato-launcher varieties` | 品種プリセット: `russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi` |
| `potato-launcher views` | 可視化 8 種類の一覧 |
| `potato-launcher peel [--width w] [--depth h]` | ピーラーでむく: 捨てる身、帯の長さと広げた形、必要な帯の本数（`--png`, `--svg`, `--json`。デフォルトのメッシュはレベル 6） |
| `--shape NAME`, `--variation v` | CIP の形を平均として使う、分布の広がり（0 なら平均の形そのまま） |
| `--detail 6` | プレビュー用の軽いメッシュ（デフォルトの 7 は頂点 163,842 個） |
| `--knobbiness`, `--fingers`, `--dirt`, `--greening`, `--russet-model fracture\|turing` | プリセットの値を上書き |
| `-o x.glb`, `--ply`, `--obj`, `--stl`, `--json` | glTF 2.0（等角 UV 付き）、PLY、OBJ、3D プリント用の STL、統計の JSON |
| `--bake-texture`, `--texture img.jpg` | 手続き的に作った皮をテクスチャにベイクする、または実物のジャガイモの写真を等角座標で貼る |

## 使っている数学

| 対象 | 方法 | [MATH.md](docs/MATH.md) |
|---|---|---|
| 形 | 形の式 $X_\theta$: superquadric の断面座標、ルジャンドル輪郭、Bishop フレームの方程式で曲げてねじった軸（SE(3) のロドリゲス積分） | §1.1–1.2 |
| 自己交差の防止 | 埋め込み定理: $\kappa r<1$、セルのペアごとの球チェックまたは局所チェック。チューブの太さの考え方（Litherland et al. 1999; Gonzalez–Maddocks 1999）を胴体向けに変えた 256 セルのチェック | §1.3 |
| 個体差 | ガウシアンランダム球面（対数正規の球面調和級数、次数 $l\ge3$; Muinonen 1996）、ガウスカーネルの RKHS ベクトル場の流れ。RK4 の各ステップは $h\Lambda\le\frac14$ で単射 | §1.4–1.5 |
| 品種と形のクラス | Θ 上の確率分布、チェックを通る集合への射影、混合分布。曲面から形を判定し直す基準（内接角で測った曲がり、非平面性） | §1.6–1.7 |
| ランダム生成とモーフィング | 温度付きの比率 $\pi_c^{1/T}$（ギブス分布、エントロピーは単調増加）、パラメータ座標での直線補間と大円上のガウス場（分布を保つ）、フレームごとのチェック、クーポンコレクター問題の期待値 | §1.8 |
| 曲面上の微分演算子 | intrinsic Delaunay 三角形分割（Bobenko–Springborn 2007）と signpost（Sharp–Soliman–Crane 2019）。引き伸ばされたメッシュでもコタンジェント重みが負にならず、熱核が正になる（離散最大値原理） | §0.1 |
| 表面のでこぼこ | ジャガイモの曲面上で解いた SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$ の Matérn 場（Lindgren–Rue–Lindström 2011、ν = 3）。法線方向の変位が焦点面を越えないように抑えて immersion を保つ | §2 |
| 目の位置 | 茎の葉序と同じ黄金角（137.508°）のらせん、アルキメデスの円筒写像（面積を保つ） | §3 |
| 目の形 | 離散 Levi-Civita 接続と vector heat method の log map（Sharp–Soliman–Crane 2019）で作った測地極座標上のくぼみと眉。目ごとにレベル 7 のローカルパッチで計算 | §4 |
| こぶと指 | コンパクト台の Wendland 成長場の流れ。指は先端で伸びるこぶ。増えた体積はレイノルズの輸送定理で計算 | §5 |
| 皮の亀裂 | 面積ひずみを強度にした非一様ポアソン過程（Lewis–Shedler の間引き法）とボロノイ図の亀裂網 | §6.1 |
| 皮目 | Yuksel の sample elimination で作ったブルーノイズの点 | §6.2 |
| テクスチャ座標 | conformalized mean curvature flow とメビウス（Douady–Earle）正規化で求めた等角写像、メルカトルの等温座標 | §7 |
| 置いたときの姿勢 | 凸包のうち重心がいちばん低くなる面。安定平衡であることを証明 | §8 |
| ピーラーでむく | シュタイナーの公式 $V(h)=Ah-Mh^2+\tfrac{4\pi}3h^3$、測地距離から作るらせん $d/w-\psi/2\pi\in\mathbb Z$、測地曲率で広げた皮とガウス・ボネ、持続性で数える極大（モース理論） | §10 |

計算の重い場は正二十面体メッシュのレベル 5〜6 で解き、レベル 7 に補間します。階層が入れ子になっているので、レベル 5 の区分線形関数はレベル 7 でもまったく同じ関数です（§0）。

## 生成のたびにチェックする定理

| 定理 | 離散版 | 状態 |
|---|---|---|
| 埋め込み | 形の式の曲面が自己交差しない: $\kappa r<1$、セルのペアごとの球チェックまたは局所チェック | 256 セルのチェック。失敗したら通るまで軸をまっすぐにする |
| オイラー標数 | $V-E+F=2$ | 厳密 |
| ガウス・ボネ（デカルト） | $\sum_i(2\pi-\Theta_i)=4\pi$ | 厳密（誤差 $\sim10^{-11}$） |
| 離散最大値原理 | intrinsic Delaunay のコタンジェント重み $\ge0$、したがって $(M+tL)^{-1}\ge0$ | チェック |
| Immersion | でこぼこの変位 $X+hn$ で $1+h\kappa_i\ge\tfrac12>0$（焦点面を越えない） | 構成上保証、チェック |
| ホロノミー | 離散接続の面ホロノミーの和 $\sum_fK_f=4\pi$ | 厳密 |
| ポアンカレ・ホップ | ベクトル場と n-方向場の面インデックスの和 $=\chi=2$ | 厳密、整数（n-方向場は $\tfrac1n\mathbb Z$） |
| バンチョフの臨界点定理 | 区分線形関数で 極大 + 極小 − 鞍点 $=2$ | 厳密、整数 |
| ウィルモア不等式 | $W/4\pi\ge1$、等号は球のときだけ | 連続版の定理。離散 $W$ は近似 |
| 単射性 | 等角写像で裏返った面がない | チェック |
| 安定姿勢 | 重心を床に投影した点が、床に接している面の中にある | 証明（MATH.md §8）、テスト |

「厳密」は浮動小数点の丸め誤差の範囲で成り立つという意味です。値はすべて `Potato.stats` に保存されます。近似が入る段階は、誤差と合わせて [MATH.md §12](docs/MATH.md#12-한계) にまとめました。

## 可視化

`--view NAME` でジャガイモの上に場をひとつ描けます。等高線と格子は、ピクセルごとに補間したスカラー場の画面上の勾配から描くので、線の太さが一定になります。測地線と流線は rotation-minimizing frame で作った細いチューブです。

| | |
|---|---|
| <img src="docs/img/russet_conformal.jpg" alt="等角格子"> **conformal**: 等角写像の等温座標。正方形は大きさだけが変わり、形は正方形のままです | <img src="docs/img/russet_umbilics.jpg" alt="曲率線と臍点"> **umbilics**: 曲率線と臍点。臍点は指数 $\pm\tfrac12$ の line field の特異点で、和は 2 です |
| <img src="docs/img/russet_logmap.jpg" alt="log map"> **logmap**: 目ごとにとった測地極座標（vector heat method） | <img src="docs/img/russet_geodesic.jpg" alt="測地距離"> **geodesic**: 頂部の目から測った heat method の測地距離と、各目からそこまでの測地線 |
| <img src="docs/img/russet_morse.jpg" alt="モース理論"> **morse**: こぶの場の等高線と区分線形の臨界点（Banchoff 1967） | <img src="docs/img/russet_gauss.jpg" alt="ガウス曲率"> **gauss**: こぶのスケールでのガウス曲率と、それが 0 になる曲線（放物曲線） |
| <img src="docs/img/russet_phyllotaxis.jpg" alt="葉序のらせん"> **phyllotaxis**: 目を結ぶ黄金角のらせん | <img src="docs/img/russet_fracture.jpg" alt="亀裂"> **fracture**: 面積ひずみ（対数）と、そこから生じたポアソン・ボロノイ亀裂網 |

## コード構成

| モジュール | 内容 |
|---|---|
| `morphospace.py` | 形の式 $X_\theta$、Bishop 軸と SE(3) 積分、交差チェック、確率分布・射影・混合・温度、2 つの形のあいだの補間、CIP の 17 形状、形の判定 |
| `harvest.py` | 分布全体から n 個サンプリング（`harvest`）、置いた姿勢のまま並べる（`lay_out`） |
| `mesh.py` | メッシュのデータ構造、正二十面体の階層と補間演算子、法線と面積 |
| `dec.py` | コタンジェントラプラシアン、質量行列、角欠損、heat method による距離、主曲率（Rusinkiewicz 2004） |
| `intrinsic.py` | intrinsic Delaunay フリップ、signpost、intrinsic 演算子、境界のあるローカルパッチの log map |
| `connection.py` | 離散 Levi-Civita 接続、n-方向接続ラプラシアン、vector heat method、log map、面インデックス、曲率線と臍点、バンチョフ指数 |
| `random_fields.py` | 球面調和関数、単位分散の等方場とガウシアンランダム球面、分布を保つ大円の経路、SPDE の Matérn 場 |
| `shape.py`, `flow.py` | 超楕円体の半径、Wendland カーネル、許容オフセット / RKHS の流れ、Wendland 成長場 |
| `skin.py`, `curves.py` | 亀裂網、皮目、色 / rotation-minimizing frame とチューブメッシュ |
| `conformal.py`, `web.py` | 等角写像、quasiconformal dilatation、テクスチャのベイク、Web 用アセット |
| `potato.py`, `varieties.py` | パイプライン全体（`PotatoParams.random` を含む）と品種プリセット |
| `peel.py` | ピーラーでむく: シュタイナーの体積、らせんの抽出、測地曲率と展開、持続性で数える極大 |
| `render.py`, `viz.py`, `export.py` | numpy 製のソフトウェアレンダラー（シャドウマップ、AO、数学オーバーレイ）、可視化、glTF・PLY・OBJ・STL の書き出し |

- `examples/gallery.py`: 上の品種画像と Web 用アセット（GLB、正規化した JSON 形状、ベイクした色と object-space ノーマルマップ）を生成
- `examples/atlas.py`: 17 形状の画像、形の式のモード、混合分布、判定の混同行列を生成
- `examples/readme.py`: この README の上の画像とモーフィングの GIF を生成（ffmpeg が必要）
- `site/index.html`: ウェブデモのページ。形の式、交差チェック、むく計算を JavaScript に移しています。レンダリング画像は `site-assets` ブランチにあり、GitHub Actions が両方を合わせて Pages に載せます。

## テスト

```bash
pytest
```

132 個のテストが、上で挙げた性質を直接チェックします。たとえば次のようなものです。

- まっすぐなジャガイモの幅と長さがちょうど $W$ と $L$ になるか、17 形状がすべて交差チェックを通るか
- わざと作った自己交差をチェックが見つけるか
- 境界にある θ にどんなランダム球面を掛けても、軸をまっすぐにしてチェックを通せるか、まっすぐにするのは必要な分だけか
- 円弧の軸の曲がりを内接角で正確に読めるか、分布からサンプリングしたジャガイモが元のクラスに判定されるか
- 温度を上げるとクラスのエントロピーが大きくなるか、温度 $T=1$ で 600 個サンプリングしてもピアソンの検定が混合比率を棄却しないか
- 大円の経路はランダム球面の分散を保ち、線形補間は保たないか、くびれの数が切り替わる瞬間も曲面が連続か、2 つのランダムなジャガイモのあいだのすべてのフレームがチェックを通るか
- 任意の n-方向場（n = 1…4）でポアンカレ・ホップの和が χ になるか
- RKHS の流れのヤコビアンが正で、逆向きに戻したときの誤差が $10^{-6}$ 未満か
- 三軸楕円体で臍点がちょうど 4 個（すべて指数 +½）出て、閉じた式で求めた位置と一致するか
- わざと悪く三角形分割した球面で、intrinsic Delaunay が負の重みをすべて消し、heat method の距離誤差を 53% から 0.9% に減らすか
- 床に置いたジャガイモの重心の投影点が床に接している面の中にあるか、複数個を並べたとき互いに重ならず、すべて床の上にあるか
- 球でシュタイナーの公式がぴったり合い、1 本のらせんの幅が一定で、広げた皮が 1 周ごとにガウス・ボネの言うとおりに回るか

## ドキュメント

[docs/MATH.md](docs/MATH.md)（韓国語）に、各段階の定義、離散化の方法、成り立つ性質とその確かめ方をまとめています。コードとドキュメントの内容が食い違っていたらバグなので、issue で教えてください。証明もいくつか入っています。

- 埋め込み定理、内接角による曲がりの読み取り、置いた姿勢の安定性
- ホロノミーの公式、Delaunay 最大値原理、平行曲面の immersion 条件
- RK4 の単射条件、Wendland 場の発散、メルカトルの等温座標
- 温度に対するエントロピーの単調性、大円の経路が分布を保つこと

## 制限事項

- 交差チェックはメッシュの頂点で行っています。頂点のあいだの三角形まで膨らませて調べることはしていません。
- でこぼこの段階の immersion は保証されていますが、目、亀裂、細かいでこぼこの法線方向の変位は、振幅が曲率半径よりずっと小さいという前提に頼っています。
- 形の判定基準はこのプロジェクトで決めた値です。CIP の基準書は形を絵でしか定義していないので、長さ/幅の範囲が接している普通の形どうしは判定を間違えることがあります。
- 細長い品種では、球面パラメータ化の三角形が 3 倍ほど引き伸ばされます。intrinsic Delaunay で演算子は直りますが解像度までは上がらないので、ごく細い部分（fingerling の一部の目）に薄い筋が残ります（MATH.md §12）。
- モーフィングの途中のフレームは、分布からサンプリングしたジャガイモではありません。2 つのクラスのあいだを通る形なので、判定し直すと隣のクラスになることがあります。
- むく計算は、帯が伸び縮みしないと仮定しています。らせん形や鎌形のようにねじれた形では、周と周の間隔がそろいません（MATH.md §12）。
- 品種プリセット、クラスの平均、混合比率は、実際の品種や CIP の絵を見て似せた値で、実測値ではありません。

## 引用

引用するときは [CITATION.cff](CITATION.cff) を使ってください。GitHub のページ右側にある「Cite this repository」でも同じ情報が見られます。

## ライセンス

[MIT](LICENSE)
