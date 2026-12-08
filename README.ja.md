# tuberosum

[한국어](README.md) | [English](README.en.md) | **日本語**

[![tests](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml/badge.svg)](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml)

ジャガイモを数学で作る Python ライブラリです。

![tuberosum harvest -n 40 --seed 0 で作ったジャガイモ 40 個](docs/img/harvest.jpg)

全体の形はパラメータ 14 個の式ひとつで決めて、表面のでこぼこや目、皮の模様はその曲面の上に別に載せています。パラメータは確率分布からサンプリングするので、シードを変えれば別のジャガイモになります。上の画像は `tuberosum harvest -n 40 --seed 0` で作った 40 個です。

曲面が自己交差しない条件は証明してあり、ジャガイモを生成するたびにガウス・ボネの定理などが実際のメッシュで成り立っているかをチェックしています。数式と証明は [docs/MATH.md](docs/MATH.md)（韓国語）にあります。

## 使用例

<img width="300" align="right" src="docs/img/russet.jpg" alt="russet、シード 7">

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

`preset` の第 1 引数は品種です（`russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi`）。形や品種まで全部ランダムにしたい場合は `PotatoParams.random(seed=7)` を使います。

CLI だとこうなります。

```bash
tuberosum generate --variety russet --seed 7 -o russet.glb --png russet.png
```

## インストール

Python 3.10 以上と numpy、scipy が必要です。PyPI にはまだ公開していません。

```bash
pip install git+https://github.com/DevScaryCat/tuberosum.git
```

開発用にインストールする場合:

```bash
git clone https://github.com/DevScaryCat/tuberosum.git
cd tuberosum
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

`examples/readme.py` で README のアニメーションを作り直すときだけ ffmpeg も必要です。

## CLI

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

よく使うコマンド:

```bash
tuberosum generate --random --seed 7 --png potato.png       # 形も品種もランダム
tuberosum generate --shape spiral --seed 3 --stl spiral.stl  # 形を指定、3D プリント用の STL
tuberosum harvest -n 24 --png harvest.png                    # 24 個まとめて
```

`--detail 6` を付けるとメッシュが 4 分の 1 になって、かなり速くなります（デフォルトの 7 は頂点 163,842 個）。出力は GLB（`-o`）、PLY、OBJ、STL、PNG、JSON に対応していて、オプションの一覧は `tuberosum generate --help` で見られます。

`harvest` はジャガイモごとのシードも出力します。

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

`read back as` は曲面だけから判定し直した形で、`→` が付いている行はサンプリングした形と判定結果が違うものです。同じシードからは必ず同じジャガイモができるので、気に入ったものだけを作り直せます。たとえば上の 8 番（spiral、purple）は次のコマンドで作り直せます。

```bash
tuberosum generate --random --temperature inf --detail 6 --seed 684899372
```

変な形のジャガイモが出たら、コマンドとシードを書いて issue を立ててください。

## しくみ

### 形の式

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x$$

単位球面上の点 $u$ をまず superquadric $|x|^p+y^2+z^2\le1$ の表面に移して $(x,y,z)$ を得ます。$x$ を長さ方向の座標にして、中心軸 $\gamma$ 上のその位置の断面に $y,z$ を広げます。断面の大きさは幅 $W$ と厚さ $T$ に輪郭関数 $\hat m(x)$ を掛けたものです。$\hat m$ はルジャンドル多項式 $P_1,P_2,P_3$ の係数で卵形・紡錘形・こん棒形の輪郭を作り、くびれはそこに掛ける項として入れています。中心軸は曲率と曲がる向きを与えて Bishop フレームの微分方程式を解いて求めるので、鎌形やらせん状にねじれたジャガイモも同じ式で表せます。

パラメータは長さ、幅、厚さ、両端の丸み、輪郭の係数 3 つ、くびれの数と深さ、軸の曲がり方に関するもの 4 つ、断面のねじれで、合わせて 14 個です。これだけで国際ポテトセンター（CIP）の塊茎形状の分類 17 種類をすべて作れます。

| compressed | round | ovoid | obovoid | elliptic | oblong |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130"> | <img src="docs/img/shapes/round.jpg" width="130"> | <img src="docs/img/shapes/ovoid.jpg" width="130"> | <img src="docs/img/shapes/obovoid.jpg" width="130"> | <img src="docs/img/shapes/elliptic.jpg" width="130"> | <img src="docs/img/shapes/oblong.jpg" width="130"> |

| long_oblong | elongated | flattened | clavate | reniform | fusiform |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/long_oblong.jpg" width="130"> | <img src="docs/img/shapes/elongated.jpg" width="130"> | <img src="docs/img/shapes/flattened.jpg" width="130"> | <img src="docs/img/shapes/clavate.jpg" width="130"> | <img src="docs/img/shapes/reniform.jpg" width="130"> | <img src="docs/img/shapes/fusiform.jpg" width="130"> |

| falcate | spiral | digitate | concertina | tuberosed |
|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/falcate.jpg" width="130"> | <img src="docs/img/shapes/spiral.jpg" width="130"> | <img src="docs/img/shapes/digitate.jpg" width="130"> | <img src="docs/img/shapes/concertina.jpg" width="130"> | <img src="docs/img/shapes/tuberosed.jpg" width="130"> |

各画像はその形の分布からサンプリングしたジャガイモで、ラベルは曲面だけを見て判定し直した結果です（`examples/atlas.py`）。

曲面が自己交差しないように、軸の曲率 $\kappa$ と断面の半径 $r$ に条件を付けています。$\kappa r<1$ なら局所的に折れ曲がりません。軸全体の曲がり $\beta$ と先端に向かって強くなる曲がり $\sigma$ が $\beta+\sigma\le\pi/2$ かつ $(\beta+2\sigma)W/2L<1$ を満たせば、全体としても交差しません（[証明](docs/MATH.md#13-매장-정리)）。この範囲から外れる形は、胴体を 256 個のセルに分けてセルのペアごとに調べ、だめなら通るまで軸を少しずつまっすぐにします。

### ランダムサンプリング

形のクラスごとに平均パラメータ $\theta_c$ があり、実際のジャガイモはその周りからサンプリングします。長さと比率は対数正規分布でばらつかせ、17 種類を混ぜる重み $\pi_c$ はよくある形がよく出るように決めました。実測データがないので、この重みは適当に決めた値です。

$$\mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

$\Pi$ は上の交差チェックを通るまで軸をまっすぐにする射影です。`--temperature` で $T$ を指定し、1 なら元の重みのまま、`inf` なら 17 種類が同じ確率で出ます。$T$ を上げると、形の分布のエントロピーは単調に増えます（MATH.md §1.8）。

同じ形でも 1 個ずつ少し違うように、さらに 2 つ加えています。球面調和関数 $l=3,\dots,6$ で作ったガウシアンランダム球面を半径に掛け、$\mathbb R^3$ のランダムなベクトル場（RKHS）に沿って胴体全体を少しだけ流します。この流れは微分同相写像なので、曲面が裂けたり自己交差したりはしません。

分布がちゃんと働いているかは、形の名前を判定し直して確かめました。クラスごとに 16 個、計 240 個をサンプリングして曲面だけから判定したところ 226 個（94%）が正解で、外れたものはほとんどが長さ/幅の範囲が隣り合う形どうしでした。digitate と tuberosed はこぶの数で判定するので、このテストからは外しています。

### 表面のディテール

形が決まったら、残りはその曲面の上で計算します。

- でこぼこ: 曲面上で SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$ を解いて得た Matérn 場を法線方向に足します。変位が焦点面を越えないように抑えているので、曲面は折れ曲がりません。
- 目: ジャガイモは塊茎（茎が太ったもの）なので、目は葉序と同じく黄金角（137.5°）のらせんに沿って並びます。目ごとに測地極座標（log map）をとって、その座標でくぼみを彫ります。
- こぶと指: 目の近くでだけ 0 でないベクトル場の流れでふくらませます。
- 皮: russet の網目模様は、表面がよく伸びたところほど亀裂が多くなるポアソン過程とボロノイ図で作り、皮目はブルーノイズで散らします。
- テクスチャ座標: ジャガイモを球面に移す等角写像から得ます。

曲面上の微分演算子は intrinsic Delaunay 三角形分割の上で計算しています。細長いジャガイモでメッシュが引き伸ばされても、コタンジェント重みが負になりません。

### チェック

ジャガイモを生成するとこんなログが出ます。整数や $4\pi$ になるはずの値が丸め誤差の範囲を超えてずれていたらバグです。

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

### モーフィング

<p align="center"><img src="docs/img/morph.gif" width="480" alt="ランダムに引いたジャガイモ 8 個のあいだのモーフィング"></p>

2 つのジャガイモを補間するとき、長さと比率は対数スケールで、曲がる向きは円周上の短いほうの弧に沿って動かします。くびれの数は整数なので、深さが 0 になった瞬間にだけ切り替えます。

ランダム球面は $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$ で補間します。線形補間だと真ん中で分散が半分になり、ジャガイモが目に見えてつるつるになってしまいます。こうするとどのフレームも同じ分布に従います。2 つの形のあいだの区間が交差チェックを必ず通るとは限らないので（1200 個中 1 個が失敗）、フレームごとにチェックし直しています。上の GIF の 232 フレームはすべて通りました。

## 可視化

`--view NAME` を付けると、ジャガイモの上に場をひとつ描いた画像を `--png` のファイルの隣に保存します。

| conformal | umbilics | logmap | geodesic |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_conformal.jpg" width="200"> | <img src="docs/img/russet_umbilics.jpg" width="200"> | <img src="docs/img/russet_logmap.jpg" width="200"> | <img src="docs/img/russet_geodesic.jpg" width="200"> |

| morse | gauss | phyllotaxis | fracture |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_morse.jpg" width="200"> | <img src="docs/img/russet_gauss.jpg" width="200"> | <img src="docs/img/russet_phyllotaxis.jpg" width="200"> | <img src="docs/img/russet_fracture.jpg" width="200"> |

- `conformal`: 等角写像の格子（正方形は大きさだけが変わり、形は保たれる）
- `umbilics`: 曲率線と臍点（指数の和は 2）
- `logmap`: 目ごとの測地極座標
- `geodesic`: 頂部の目からの測地距離と、ほかの目からそこへの測地線
- `morse`: こぶの高さの等高線と臨界点（極大 + 極小 - 鞍点 = 2）
- `gauss`: ガウス曲率と、それが 0 になる曲線
- `phyllotaxis`: 目を結ぶ黄金角のらせん
- `fracture`: 表面の伸びと、それによってできた亀裂

## ディレクトリ構成

```text
src/tuberosum/
  morphospace.py    形の式、交差チェック、確率分布、CIP の 17 形状、形の判定
  random_fields.py  球面調和関数、ガウシアンランダム球面、曲面上の SPDE
  flow.py           RKHS フロー、こぶと指
  mesh.py           正二十面体メッシュとその階層
  dec.py            コタンジェントラプラシアン、heat method による距離、主曲率
  intrinsic.py      intrinsic Delaunay 三角形分割
  connection.py     離散接続、vector heat method、log map、臍点
  skin.py           亀裂、皮目、色
  conformal.py      球面への等角写像、テクスチャ
  varieties.py      品種プリセット
  potato.py         パイプライン全体
  harvest.py        複数個のサンプリングと配置
  viz.py            可視化
  render.py         numpy 製レンダラー
  export.py         GLB、PLY、OBJ、STL の書き出し
  cli.py            CLI
examples/           README とドキュメントの画像を作るスクリプト
docs/MATH.md        数学のドキュメント
```

## テスト

```bash
pytest
```

テストは 125 個あり、全部流すと数分かかります。ほとんどは上で説明した性質を直接チェックするものです。まっすぐなジャガイモの長さと幅がちょうど $L$ と $W$ になるか、わざと自己交差させた曲面を交差チェックが見つけるか、三軸楕円体で臍点がちょうど 4 個出るか、といったものです。

## 既知の問題

- 交差チェックはメッシュの頂点ベースです。頂点のあいだの三角形までは見ていません。
- 折れ曲がらない保証があるのは大きなでこぼこまでです。目、亀裂、細かいでこぼこは、変位が曲率半径よりずっと小さいという前提に頼っています。
- 形の判定基準は自分で決めたものです。CIP の基準は形を絵でしか定義していません。
- 細長い品種ではメッシュの三角形が 3 倍ほど引き伸ばされ、ごく細い目のいくつかに薄い筋が残ります。
- 品種プリセットとクラスごとの重みは実測値ではありません。

誤差の詳細は [MATH.md §11](docs/MATH.md#11-한계) にあります。

## 参考文献

全リストは [MATH.md](docs/MATH.md#참고문헌) にあります。主に参考にしたもの:

- Gómez, R. (2006). *Guía para las caracterizaciones morfológicas básicas en colecciones de germoplasma de papa*. Centro Internacional de la Papa.
- Muinonen, K., Nousiainen, T., Fast, P., Lumme, K., Peltoniemi, J. I. (1996). Light scattering by Gaussian random particles. *JQSRT* 55(5).
- Lindgren, F., Rue, H., Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: the SPDE approach. *J. R. Stat. Soc. B* 73(4).
- Bobenko, A. I., Springborn, B. A. (2007). A discrete Laplace-Beltrami operator for simplicial surfaces. *Discrete Comput. Geom.* 38(4).
- Crane, K., Weischedel, C., Wardetzky, M. (2013). Geodesics in heat. *ACM TOG* 32(5).
- Sharp, N., Soliman, Y., Crane, K. (2019). Navigating intrinsic triangulations. *ACM TOG* 38(4).
- Sharp, N., Soliman, Y., Crane, K. (2019). The Vector Heat Method. *ACM TOG* 38(3).
- Kazhdan, M., Solomon, J., Ben-Chen, M. (2012). Can mean-curvature flow be modified to be non-singular? *Computer Graphics Forum* 31(5).
- Vogel, H. (1979). A better way to construct the sunflower head. *Math. Biosciences* 44.

## ライセンス

MIT

論文などで引用する場合は、リポジトリ右側の「Cite this repository」を使ってください。
