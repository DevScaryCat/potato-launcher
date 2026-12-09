<p align="center">
  <img src="docs/img/harvest.jpg" width="100%" alt="potato-launcher harvest -n 40 --seed 0으로 생성한 감자 40개. CIP 모양 17종이 모두 들어 있다">
</p>

<h1 align="center">Potato launcher</h1>

<p align="center">
  <b>수학으로 만드는 감자</b><br>
  모양 공식 하나와 파라미터 확률분포로 매번 다른 감자 3D 모델을 생성하는 파이썬 라이브러리
</p>

<p align="center">
  <img alt="python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776ab?logo=python&logoColor=white">
  <img alt="dependencies: numpy, scipy" src="https://img.shields.io/badge/dependencies-numpy%20%C2%B7%20scipy-4d77cf">
  <a href="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/DevScaryCat/potato-launcher/actions/workflows/tests.yml/badge.svg"></a>
  <img alt="17 CIP shapes" src="https://img.shields.io/badge/CIP%20shapes-17-c8a165">
  <a href="LICENSE"><img alt="MIT license" src="https://img.shields.io/badge/license-MIT-blue"></a>
</p>

<p align="center">
  <a href="https://devscarycat.github.io/potato-launcher/"><b>웹 데모</b></a> ·
  <a href="docs/MATH.md"><b>수학 문서</b></a> ·
  <a href="#빠른-시작"><b>빠른 시작</b></a> ·
  <a href="README.en.md"><b>English</b></a> ·
  <a href="README.ja.md"><b>日本語</b></a>
</p>

<p align="center"><sub>위 이미지: <code>potato-launcher harvest -n 40 --seed 0</code>으로 생성한 감자 40개. 모양, 품종, 크기를 하나도 지정하지 않았고 40개 모두 자기 교차 검사를 통과했습니다.</sub></p>

---

감자 모양을 식 하나로 표현합니다. 흔히 떠올리는 감자 모양 $\theta_0$에서 파라미터 θ를 바꾸면 국제감자센터(CIP)가 쓰는 감자 모양 분류 17종이 모두 같은 식에서 나옵니다. θ를 확률분포에서 샘플링하기 때문에 아무것도 지정하지 않아도 매번 다른 감자가 생성됩니다.

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x,\quad \tau(x)=\tfrac{\Delta\tau}2\,x$$

- 감자 하나는 구면 $S^2$를 $\mathbb R^3$에 임베딩한 곡면과, 그 위에 정의된 필드들로 이루어집니다. 표면 기복, 눈, 혹, 껍질 균열, 피목이 각각 수식으로 정의되어 있습니다.
- 식이 만드는 곡면이 자기 교차하지 않을 조건(매장 정리)을 증명했고, 감자를 만들 때마다 검사합니다. 검사에 실패하면 통과할 때까지 축을 조금씩 폅니다.
- 품종과 모양 클래스는 θ에 대한 확률분포로 정의하고, 온도 $T$로 클래스 비율 $\pi_c^{1/T}$를 조절합니다. 생성된 곡면만 보고 모양을 다시 분류해서 의도한 모양이 실제로 나오는지 확인합니다.
- 감자를 만들 때마다 가우스-보네, 푸앵카레-호프, 반초프, 윌모어 정리가 그 메쉬에서 성립하는지 검사합니다.
- 의존성은 `numpy`와 `scipy`뿐이고, 렌더러도 numpy로 직접 구현했습니다.

설치하지 않고 [웹 데모](https://devscarycat.github.io/potato-launcher/)에서 θ를 바꿔 보고 감자를 필러로 깎아 볼 수 있습니다. 모양 공식과 깎기 계산을 자바스크립트로 옮겨서 브라우저에서 바로 계산합니다.

## 모핑

<p align="center">
  <img src="docs/img/morph.gif" width="520" alt="랜덤으로 뽑은 감자 8개 사이를 같은 식으로 보간한 애니메이션">
</p>

랜덤으로 뽑은 감자 8개 사이를 같은 식으로 보간한 애니메이션입니다.

- θ는 파라미터마다 맞는 좌표에서 직선으로 보간합니다. 길이와 비율은 로그 스케일로, 휘는 방향은 원 위의 짧은 호를 따라 움직입니다. 잘록한 곳의 개수는 정수라서 깊이가 0이 되는 순간에 바꾸고, 그래서 곡면이 중간에 튀지 않습니다.
- 랜덤 구면은 대원을 따라 $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$로 보간합니다. $\cos^2+\sin^2=1$이라서 모든 프레임의 불규칙성이 같은 분포를 따릅니다. 선형 보간을 하면 중간 지점에서 분산이 절반이 되어 감자가 매끈해집니다.
- 두 θ가 각각 검사를 통과해도 그 사이 구간까지 통과한다는 보장은 없어서(1200개 중 1개 실패) 프레임마다 다시 검사합니다. 위 GIF의 232프레임은 전부 통과했습니다.
- 카메라가 고정되어 있어서 크기 비율은 실제와 같습니다. 자세한 내용은 [MATH.md §1.8](docs/MATH.md#18-랜덤-생성과-모핑)에 있습니다.

## 필러로 깎기

<p align="center">
  <img src="docs/img/peel.jpg" width="640" alt="russet 감자를 정단부터 너비 15 mm 띠로 깎는 중. 바닥에 편 껍질은 처음에 돌돌 말리다가 곧게 펴진다">
</p>

```bash
potato-launcher peel --seed 7 --width 15 --depth 1 --png peel.png
```

감자를 정단 눈부터 너비 $w$, 두께 $h$인 띠 하나로 깎을 때 버리는 살, 띠의 길이와 펼친 모양, 필요한 띠 수를 계산합니다. 웹 데모에서는 같은 계산을 값을 바꿔 가며 볼 수 있습니다.

- 버리는 살은 슈타이너 공식 $V(h)=A\,h-M\,h^2+\tfrac{4\pi}{3}h^3$으로 구합니다. 마지막 항의 $4\pi$는 가우스-보네 정리에서 나오므로 모양과 상관없습니다. russet seed 7을 1 mm로 깎으면 20.2 cm³(8.4 %)를 버리고, 같은 부피의 공보다 11 % 더 버립니다.
- 날이 지나는 길은 $d/w-\psi/2\pi\in\mathbb Z$입니다. $d$는 정단에서 잰 측지 거리, $\psi$는 양 끝을 한 번씩 감아 도는 각입니다. 바퀴 사이가 어디서나 $w$에 가까워서 띠 길이는 $A/w$와 거의 같습니다(1.38 m, $A/w$ = 1.39 m).
- 바닥에 편 껍질은 한 바퀴마다 $2\pi-\int_D K\,dA$만큼 돕니다($D$는 이미 깎은 부분). 그래서 처음에는 돌돌 말리다가, 깎은 부분에 곡률이 $2\pi$ 모이는 허리에서 곧게 펴지고, 그 뒤로는 반대쪽으로 말립니다.
- 띠가 몇 줄 필요한지는 측지 거리의 극댓값 개수로 정합니다(모스 이론). 폭이 $w$보다 작은 혹은 지속성으로 걸러 냅니다.

자세한 내용은 [MATH.md §10](docs/MATH.md#10-필러로-깎기)에 있습니다.

## 랜덤 생성

```bash
potato-launcher generate --random --seed 7 --png potato.png           # 모양, 개체, 품종을 전부 랜덤으로
potato-launcher harvest -n 24 --png harvest.png --json harvest.json   # 24개를 생성해서 한 장에 배치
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

- `--temperature T`로 모양 클래스 비율 $\pi_c^{1/T}$를 조절합니다.
  - `1`: 원래 비율 그대로라서 흔한 모양이 자주 나옵니다(`generate --random` 기본값).
  - `inf`: 17종이 같은 확률로 나옵니다(`harvest` 기본값).
  - $T$를 올릴수록 클래스 분포의 엔트로피가 커집니다(MATH.md §1.8).
- 표에 나온 시드로 같은 감자를 다시 만들 수 있습니다. 예를 들어 `potato-launcher generate --random --temperature inf --detail 6 --seed 684899372`를 실행하면 8번 감자(나선형, 보라색, 93 × 61 × 38 mm, 79 g)가 그대로 나옵니다.
- `→`는 샘플링한 클래스와 곡면에서 다시 분류한 결과가 다른 경우입니다. 대부분 길이/너비 범위가 맞닿은 이웃 모양끼리 헷갈린 경우입니다.

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.harvest import harvest, lay_out

pot = generate(PotatoParams.random(seed=7))        # 혼합 분포 μ에서 하나 샘플링
pot.params.shape_class, pot.stats["shape_class"]    # 샘플링한 클래스, 곡면에서 다시 분류한 클래스

pots = harvest(12, seed=0)                          # T = ∞: 모든 클래스가 같은 확률로
table = lay_out([p.tuber for p in pots])            # 바닥에 놓인 자세 그대로, 겹치지 않게 배치
```

## 품종 프리셋

<p align="center">
  <img src="docs/img/russet.jpg" width="32%" alt="러셋 감자">
  <img src="docs/img/yukon_gold.jpg" width="32%" alt="유콘 골드 감자">
  <img src="docs/img/red.jpg" width="32%" alt="붉은 감자">
  <br>
  <img src="docs/img/purple.jpg" width="32%" alt="보라 감자">
  <img src="docs/img/fingerling.jpg" width="32%" alt="핑거링 감자">
  <img src="docs/img/sumi.jpg" width="32%" alt="수미 감자">
</p>
<p align="center"><sub>russet, yukon gold, red, purple, fingerling, 수미. 전부 이 저장소의 소프트웨어 렌더러로 렌더링했습니다.</sub></p>

## 모양 공식과 CIP 17종

| 기호 | `Shape` 필드 | 의미 |
|---|---|---|
| $L,\ W/L,\ T/W$ | `length`, `width_ratio`, `flatness` | 축 길이, 너비 비율, 단면의 두께/너비 비 |
| $p$ | `bluntness` | 양 끝의 뭉툭한 정도. superquadric $\lvert x\rvert^p+y^2+z^2\le1$의 지수 |
| $\varepsilon,\ \zeta,\ \chi$ | `egg`, `spindle`, `club` | 윤곽의 르장드르 계수(달걀형, 방추형, 곤봉형) |
| $k,\ \delta$ | `necks`, `neck_depth` | 잘록한 곳의 개수와 깊이 |
| $\beta,\ \sigma$ | `bend`, `sickle` | 축 전체의 균일한 휨, 끝으로 갈수록 커지는 휨 |
| $\omega,\ \psi_0,\ \Delta\tau$ | `coil`, `plane`, `twist` | 휘는 평면이 축을 따라 회전하는 양과 시작 방향, 단면의 비틀림 |

- 축 $\gamma$는 Bishop 프레임 방정식 $\gamma'=T,\ T'=\kappa_1N_1+\kappa_2N_2$를 풀어서 구합니다.
  - 곡률은 $\kappa=(\beta+\sigma(1+\hat s))/L$, 휘는 방향은 $\psi=\psi_0+\tfrac12\omega\hat s$입니다.
  - 적분은 SE(3)에서 로드리게스 공식으로 정확하게 계산합니다.
- $\hat m$은 르장드르 윤곽 $e^{\varepsilon P_1+\zeta P_2+\chi P_3}$에 잘록한 부분을 만드는 인자를 곱해 정규화한 함수입니다. 축이 곧으면 너비와 길이가 정확히 $W$, $L$이 됩니다.
- 자기 교차 조건 ([MATH.md §1.3](docs/MATH.md#13-매장-정리))
  - $\kappa r<1$이면 국소적으로 접히지 않습니다(immersion).
  - $\beta+\sigma\le\pi/2$이고 $(\beta+2\sigma)W/2L<1$이면 곡면 전체가 자기 교차하지 않습니다.
  - 그 밖의 θ는 몸통을 256개 셀로 나눠 셀 쌍마다 검사합니다.

| | | | | | |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130" alt="눌린형"><br><sub>눌린형 compressed</sub> | <img src="docs/img/shapes/round.jpg" width="130" alt="둥근형"><br><sub>둥근형 round</sub> | <img src="docs/img/shapes/ovoid.jpg" width="130" alt="달걀형"><br><sub>달걀형 ovoid</sub> | <img src="docs/img/shapes/obovoid.jpg" width="130" alt="거꿀달걀형"><br><sub>거꿀달걀형 obovoid</sub> | <img src="docs/img/shapes/elliptic.jpg" width="130" alt="타원형"><br><sub>타원형 elliptic</sub> | <img src="docs/img/shapes/oblong.jpg" width="130" alt="장타원형"><br><sub>장타원형 oblong</sub> |
| <img src="docs/img/shapes/long_oblong.jpg" width="130" alt="긴 장타원형"><br><sub>긴 장타원형 long-oblong</sub> | <img src="docs/img/shapes/elongated.jpg" width="130" alt="길쭉형"><br><sub>길쭉형 elongated</sub> | <img src="docs/img/shapes/flattened.jpg" width="130" alt="납작형"><br><sub>납작형 flattened</sub> | <img src="docs/img/shapes/clavate.jpg" width="130" alt="곤봉형"><br><sub>곤봉형 clavate</sub> | <img src="docs/img/shapes/reniform.jpg" width="130" alt="콩팥형"><br><sub>콩팥형 reniform</sub> | <img src="docs/img/shapes/fusiform.jpg" width="130" alt="방추형"><br><sub>방추형 fusiform</sub> |
| <img src="docs/img/shapes/falcate.jpg" width="130" alt="낫형"><br><sub>낫형 falcate</sub> | <img src="docs/img/shapes/spiral.jpg" width="130" alt="나선형"><br><sub>나선형 spiral</sub> | <img src="docs/img/shapes/digitate.jpg" width="130" alt="손가락형"><br><sub>손가락형 digitate</sub> | <img src="docs/img/shapes/concertina.jpg" width="130" alt="아코디언형"><br><sub>아코디언형 concertina</sub> | <img src="docs/img/shapes/tuberosed.jpg" width="130" alt="혹형"><br><sub>혹형 tuberosed</sub> | |

<p align="center"><sub>CIP 감자 모양 17종(Gómez 2006). 각 모양의 분포에서 샘플링한 감자이고, 라벨은 곡면만 보고 다시 분류한 결과입니다(<code>examples/atlas.py</code>).</sub></p>

θ는 다음 분포에서 샘플링합니다.

$$\theta\sim\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

- $\mathcal N_{\rm nat}$은 파라미터별 좌표에서 더하는 가우시안 노이즈이고, 길이와 비율은 로그정규분포를 따릅니다.
- $\Pi$는 교차 검사를 통과할 때까지 축만 펴는 사영입니다.
- $\mu_1$은 모양 클래스들의 혼합 분포입니다.
- 개체별 불규칙성은 두 가지로 추가합니다.
  - 구면조화함수 $l=3,\dots,6$으로 만든 가우시안 랜덤 구면. $l=2$ 항은 θ의 너비, 두께와 역할이 겹쳐서 뺐습니다.
  - RKHS 벡터장의 흐름($\mathbb R^3$의 미분동형사상).
- 곡면만 보고 다시 분류하면 클래스당 16개씩 240개 중 226개(94%)가 원래 클래스로 분류됩니다(`examples/atlas.py`).
  - 손가락형과 혹형은 2차 생장(혹, 손가락) 개수로 분류하기 때문에 이 실험에서 제외했습니다.
  - 특이한 모양은 전부 맞았고, 틀린 것은 대부분 길이/너비나 달걀 계수 범위가 인접한 일반 모양끼리였습니다.

## 빠른 시작

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

```bash
potato-launcher generate --random --seed 7 --png potato.png       # 랜덤 감자 하나
potato-launcher harvest -n 24 --png harvest.png                    # 24개
potato-launcher peel --seed 7 --png peel.png                       # 필러로 깎기
potato-launcher generate --variety russet --seed 7 -o russet.glb --png russet.png --view conformal --view umbilics
```

감자를 생성하면 아래와 같은 리포트가 출력됩니다(russet, seed 7, 레벨 7 메쉬).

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

파이썬에서는:

```python
from potato_launcher import PotatoParams, generate
from potato_launcher.morphospace import SHAPES, Shape, embed, interpolate

pot = generate(PotatoParams.preset("sumi", shape="spiral", seed=3))
pot.stats["shape_class"]          # 'spiral'
pot.stats["embedding_certified"]  # True
pot.shape["theta"]                # 이 감자의 θ

kidney = Shape(length=100, width_ratio=0.5, bend=1.5)              # 식만으로 모양 정의
halfway = interpolate(SHAPES["round"], SHAPES["falcate"], 0.5)     # 두 모양의 중간
```

| 명령 | 설명 |
|---|---|
| `potato-launcher generate --random [--temperature T]` | 모양, 개체, 품종을 전부 랜덤으로 생성 (시드는 `--seed`) |
| `potato-launcher harvest -n N [--temperature T] [--columns C]` | N개를 생성해서 바닥에 놓인 자세로 배치한 이미지와 표 출력 |
| `potato-launcher shapes` | CIP 모양 17종의 θ와 교차 검사 결과 |
| `potato-launcher varieties` | 품종 프리셋: `russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi` |
| `potato-launcher views` | 시각화 8종 목록 |
| `potato-launcher peel [--width w] [--depth h]` | 필러로 깎기: 버리는 살, 띠 길이와 펼친 모양, 필요한 띠 수 (`--png`, `--svg`, `--json`; 기본 메쉬 레벨 6) |
| `--shape NAME`, `--variation v` | CIP 모양을 평균으로 사용, 분포의 퍼짐 정도 (0이면 평균 모양 그대로) |
| `--detail 6` | 빠른 미리보기용 메쉬 (기본값 7: 정점 163,842개) |
| `--knobbiness`, `--fingers`, `--dirt`, `--greening`, `--russet-model fracture\|turing` | 프리셋 값 덮어쓰기 |
| `-o x.glb`, `--ply`, `--obj`, `--stl`, `--json` | glTF 2.0(등각 UV 포함), PLY, OBJ, 3D 프린트용 STL, 통계 JSON |
| `--bake-texture`, `--texture img.jpg` | 절차적으로 만든 껍질을 텍스처로 베이크하거나, 실제 감자 사진을 등각 좌표로 입히기 |

## 사용한 수학

| 대상 | 방법 | [MATH.md](docs/MATH.md) |
|---|---|---|
| 모양 | 모양 공식 $X_\theta$: superquadric 단면 좌표, 르장드르 윤곽, Bishop 프레임 방정식으로 휘고 꼬인 축(SE(3) 로드리게스 적분) | §1.1–1.2 |
| 자기 교차 방지 | 매장 정리: $\kappa r<1$, 셀 쌍마다 구 검사 또는 국소 검사. 튜브 두께 개념(Litherland et al. 1999; Gonzalez–Maddocks 1999)을 몸통에 맞게 바꾼 256셀 검사 | §1.3 |
| 개체별 차이 | 가우시안 랜덤 구면(로그정규 구면조화 급수, $l\ge3$; Muinonen 1996), 가우스 커널 RKHS 벡터장의 흐름. RK4 각 스텝은 $h\Lambda\le\frac14$에서 단사 | §1.4–1.5 |
| 품종과 모양 클래스 | Θ 위의 확률분포, 검사를 통과하는 집합으로의 사영, 혼합 분포. 곡면에서 모양을 다시 분류하는 기준(내접각으로 잰 휨, 비평면성) | §1.6–1.7 |
| 랜덤 생성과 모핑 | 온도를 준 비율 $\pi_c^{1/T}$(깁스 분포, 엔트로피 단조 증가), 파라미터 좌표의 직선 보간과 대원 위의 가우시안 필드(분포 유지), 프레임마다 검사, 쿠폰 수집가 기댓값 | §1.8 |
| 곡면 위 미분 연산자 | intrinsic Delaunay 삼각분할(Bobenko–Springborn 2007)과 signpost(Sharp–Soliman–Crane 2019). 늘어난 메쉬에서도 코탄젠트 가중치가 음수가 되지 않아 열 커널이 양수(이산 최대 원리) | §0.1 |
| 표면 기복 | 감자 곡면 위에서 푼 SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$의 Matérn 필드(Lindgren–Rue–Lindström 2011, ν = 3). 법선 변위가 초점면을 넘지 않게 제한해서 immersion 유지 | §2 |
| 눈의 위치 | 줄기 잎차례의 황금각(137.508°) 나선, 아르키메데스 원통 사상(면적 보존) | §3 |
| 눈의 모양 | 이산 Levi-Civita 접속과 vector heat method의 log map(Sharp–Soliman–Crane 2019)으로 만든 측지 극좌표 위의 오목한 부분과 눈썹. 눈마다 레벨 7 로컬 패치에서 계산 | §4 |
| 혹과 손가락 | 컴팩트 지지 Wendland 성장 필드의 흐름. 손가락은 끝에서 자라는 혹. 늘어난 부피는 레이놀즈 수송 정리로 계산 | §5 |
| 껍질 균열 | 면적 변형률을 강도로 쓰는 비균질 푸아송 과정(Lewis–Shedler thinning)과 보로노이 균열망 | §6.1 |
| 피목 | Yuksel sample elimination으로 만든 블루 노이즈 점 | §6.2 |
| 텍스처 좌표 | conformalized mean curvature flow와 뫼비우스(Douady–Earle) 정규화로 구한 등각사상, 메르카토르 등온 좌표 | §7 |
| 놓인 자세 | 볼록 껍질에서 무게중심이 가장 낮아지는 면. 안정 평형임을 증명 | §8 |
| 필러로 깎기 | 슈타이너 공식 $V(h)=Ah-Mh^2+\tfrac{4\pi}3h^3$, 측지 거리로 만든 나선 $d/w-\psi/2\pi\in\mathbb Z$, 측지곡률로 펼친 껍질과 가우스-보네, 지속성으로 센 극대(모스 이론) | §10 |

계산량이 큰 필드는 정이십면체 메쉬 레벨 5~6에서 풀고 레벨 7로 보간합니다. 계층이 중첩 구조라서 레벨 5의 조각별 선형 함수가 레벨 7에서도 그대로 같은 함수입니다(§0).

## 생성할 때마다 검사하는 정리

| 정리 | 이산 버전 | 상태 |
|---|---|---|
| 매장 | 모양 공식의 곡면이 자기 교차하지 않음: $\kappa r<1$, 셀 쌍마다 구 검사 또는 국소 검사 | 256셀 검사. 실패하면 통과할 때까지 축을 폄 |
| 오일러 지표 | $V-E+F=2$ | 정확 |
| 가우스-보네 (데카르트) | $\sum_i(2\pi-\Theta_i)=4\pi$ | 정확 (오차 $\sim10^{-11}$) |
| 이산 최대 원리 | intrinsic Delaunay 코탄젠트 가중치 $\ge0$, 따라서 $(M+tL)^{-1}\ge0$ | 검사 |
| Immersion | 기복 변위 $X+hn$에서 $1+h\kappa_i\ge\tfrac12>0$ (초점면을 넘지 않음) | 구성상 보장, 검사 |
| 홀로노미 | 이산 접속의 면 홀로노미 합 $\sum_fK_f=4\pi$ | 정확 |
| 푸앵카레-호프 | 벡터장과 n-방향장의 면 인덱스 합 $=\chi=2$ | 정확, 정수 (n-방향장은 $\tfrac1n\mathbb Z$) |
| 반초프 임계점 정리 | 조각별 선형 함수에서 극대 + 극소 − 안장점 $=2$ | 정확, 정수 |
| 윌모어 부등식 | $W/4\pi\ge1$, 등호는 구일 때만 | 연속 정리, 이산 $W$는 근사 |
| 단사성 | 등각사상에서 뒤집힌 면 없음 | 검사 |
| 안정 자세 | 무게중심을 바닥에 투영한 점이 바닥과 닿는 면 안에 있음 | 증명 (MATH.md §8), 테스트 |

"정확"은 부동소수점 반올림 오차 범위 안에서 성립한다는 뜻입니다. 모든 값은 `Potato.stats`에 저장됩니다. 근사가 들어간 단계는 오차와 함께 [MATH.md §12](docs/MATH.md#12-한계)에 정리했습니다.

## 시각화

`--view NAME`으로 감자 위에 필드 하나를 그릴 수 있습니다. 등고선과 격자는 픽셀마다 보간한 스칼라 필드의 화면 공간 기울기로 그리기 때문에 선 굵기가 일정합니다. 측지선과 유선은 rotation-minimizing frame으로 만든 얇은 튜브입니다.

| | |
|---|---|
| <img src="docs/img/russet_conformal.jpg" alt="등각 격자"> **conformal**: 등각사상의 등온 좌표. 정사각형이 크기만 바뀌고 정사각형 모양은 유지됩니다 | <img src="docs/img/russet_umbilics.jpg" alt="곡률선과 배꼽점"> **umbilics**: 곡률선과 배꼽점. 배꼽점은 인덱스 $\pm\tfrac12$인 line field의 특이점이고 합은 2입니다 |
| <img src="docs/img/russet_logmap.jpg" alt="로그 사상"> **logmap**: 눈마다 잡은 측지 극좌표(vector heat method) | <img src="docs/img/russet_geodesic.jpg" alt="측지 거리"> **geodesic**: 꼭대기 눈에서 잰 heat method 측지 거리와, 각 눈에서 꼭대기 눈까지의 측지선 |
| <img src="docs/img/russet_morse.jpg" alt="모스 이론"> **morse**: 혹 필드의 등고선과 조각별 선형 임계점(Banchoff 1967) | <img src="docs/img/russet_gauss.jpg" alt="가우스 곡률"> **gauss**: 혹 스케일의 가우스 곡률과 0이 되는 곡선(포물선) |
| <img src="docs/img/russet_phyllotaxis.jpg" alt="잎차례 나선"> **phyllotaxis**: 눈을 잇는 황금각 나선 | <img src="docs/img/russet_fracture.jpg" alt="균열"> **fracture**: 면적 변형률(로그)과 이를 바탕으로 생긴 푸아송-보로노이 균열망 |

## 코드 구조

| 모듈 | 내용 |
|---|---|
| `morphospace.py` | 모양 공식 $X_\theta$, Bishop 축과 SE(3) 적분, 교차 검사, 확률분포·사영·혼합·온도, 두 모양 사이 보간, CIP 모양 17종, 모양 분류 |
| `harvest.py` | 전체 분포에서 n개 샘플링(`harvest`), 놓인 자세 그대로 배치(`lay_out`) |
| `mesh.py` | 메쉬 자료구조, 정이십면체 계층과 보간 연산자, 법선과 면적 |
| `dec.py` | 코탄젠트 라플라시안, 질량 행렬, 각 결손, heat method 거리, 주곡률(Rusinkiewicz 2004) |
| `intrinsic.py` | intrinsic Delaunay flip, signpost, intrinsic 연산자, 경계가 있는 로컬 패치의 log map |
| `connection.py` | 이산 Levi-Civita 접속, n-방향 접속 라플라시안, vector heat method, log map, 면 인덱스, 곡률선과 배꼽점, 반초프 인덱스 |
| `random_fields.py` | 구면조화함수, 단위 분산 등방 필드와 가우시안 랜덤 구면, 분포를 유지하는 대원 경로, SPDE Matérn 필드 |
| `shape.py`, `flow.py` | 초타원체 반지름, Wendland 커널, 허용 오프셋 / RKHS 흐름, Wendland 성장 필드 |
| `skin.py`, `curves.py` | 균열망, 피목, 색 / rotation-minimizing frame과 튜브 메쉬 |
| `conformal.py`, `web.py` | 등각사상, quasiconformal dilatation, 텍스처 베이크, 웹용 에셋 |
| `potato.py`, `varieties.py` | 전체 파이프라인(`PotatoParams.random` 포함)과 품종 프리셋 |
| `peel.py` | 필러로 깎기: 슈타이너 부피, 나선 추출, 측지곡률과 펼치기, 지속성으로 센 극대 |
| `render.py`, `viz.py`, `export.py` | numpy 소프트웨어 렌더러(그림자 맵, AO, 수학 오버레이), 시각화, glTF·PLY·OBJ·STL 내보내기 |

- `examples/gallery.py`: 위의 품종 이미지와 웹용 에셋(GLB, 정규화한 JSON 형상, 베이크한 색과 object-space 노멀 맵) 생성
- `examples/atlas.py`: 모양 17종 이미지, 모양 공식의 모드, 혼합 분포, 재분류 혼동 행렬 생성
- `examples/readme.py`: 이 README의 상단 이미지와 모핑 GIF 생성 (ffmpeg 필요)
- `site/index.html`: 웹 데모 페이지. 모양 공식, 교차 검사, 깎기 계산을 자바스크립트로 옮겼습니다. 렌더 이미지는 `site-assets` 브랜치에 있고, GitHub Actions가 둘을 합쳐 Pages에 올립니다.

## 테스트

```bash
pytest
```

테스트 132개가 위의 성질들을 직접 검사합니다. 예를 들면:

- 곧은 감자의 너비와 길이가 정확히 $W$, $L$인지, 17종이 모두 교차 검사를 통과하는지
- 일부러 만든 자기 교차를 검사가 잡아내는지
- 경계에 있는 θ에 어떤 랜덤 구면을 곱해도 축을 펴서 검사를 통과시키는지, 필요한 만큼만 펴는지
- 원호 축의 휨을 내접각으로 정확히 읽는지, 분포에서 샘플링한 감자를 원래 클래스로 분류하는지
- 온도를 올리면 클래스 엔트로피가 커지는지, $T=1$에서 600개를 샘플링해도 피어슨 검정이 혼합 비율을 기각하지 않는지
- 대원 경로는 랜덤 구면의 분산을 유지하고 선형 보간은 유지하지 못하는지, 잘록한 곳의 개수가 바뀌는 순간에도 곡면이 연속인지, 두 랜덤 감자 사이 모든 프레임이 검사를 통과하는지
- 임의의 n-방향장(n = 1…4)에서 푸앵카레-호프 합이 χ인지
- RKHS 흐름의 야코비안이 양수이고, 역방향 왕복 오차가 $10^{-6}$ 미만인지
- 삼축 타원체에서 배꼽점이 정확히 4개(모두 인덱스 +½)이고, 닫힌 형태로 구한 위치와 일치하는지
- 일부러 나쁘게 삼각분할한 구면에서 intrinsic Delaunay가 음수 가중치를 전부 없애고, heat method 거리 오차를 53%에서 0.9%로 줄이는지
- 바닥에 놓인 감자의 무게중심 투영점이 바닥과 닿는 면 안에 있는지, 여러 개를 배치했을 때 서로 겹치지 않고 모두 바닥 위에 있는지
- 구에서 슈타이너 공식이 정확히 맞고, 한 줄 나선의 너비가 일정하며, 펼친 껍질이 바퀴마다 가우스-보네가 말하는 만큼 도는지

## 문서

[docs/MATH.md](docs/MATH.md)에 각 단계의 정의, 이산화 방법, 성립하는 성질과 검증 방법을 정리했습니다. 코드와 문서 내용이 다르면 버그이니 이슈로 알려 주세요. 증명도 몇 가지 들어 있습니다.

- 매장 정리, 내접각으로 휨 읽기, 놓인 자세의 안정성
- 홀로노미 공식, Delaunay 최대 원리, 평행 곡면의 immersion 조건
- RK4 단사 조건, Wendland 필드의 발산, 메르카토르 등온 좌표
- 온도에 따른 엔트로피 단조성, 대원 경로의 분포 유지

## 한계

- 교차 검사는 메쉬 정점 기준입니다. 정점 사이 삼각형까지 따로 부풀려서 검사하지는 않습니다.
- 기복 단계의 immersion은 보장되지만, 눈, 균열, 미세 기복의 법선 변위는 진폭이 곡률 반지름보다 훨씬 작다는 가정에 의존합니다.
- 모양 분류 기준은 이 프로젝트에서 정한 값입니다. CIP 기준서는 모양을 그림으로만 정의하기 때문에, 길이/너비 범위가 맞닿은 일반 모양끼리는 분류가 틀릴 수 있습니다.
- 길쭉한 품종은 구면 파라미터화의 삼각형이 3배 정도 늘어납니다. intrinsic Delaunay가 연산자는 고쳐 주지만 해상도까지 늘리지는 않아서, 아주 좁은 부분(fingerling의 일부 눈)에 옅은 줄무늬가 남습니다(MATH.md §12).
- 모핑 중간 프레임은 분포에서 샘플링한 감자가 아닙니다. 두 클래스 사이를 지나가는 모양이라 다시 분류하면 이웃 클래스로 나올 수 있습니다.
- 필러 계산은 띠가 늘거나 줄지 않는다고 봅니다. 나선형이나 낫형처럼 비틀린 모양은 바퀴 사이 너비가 고르지 않습니다(MATH.md §12).
- 품종 프리셋, 클래스 평균, 혼합 비율은 실제 품종과 CIP 그림을 보고 비슷하게 맞춘 값이고 측정값이 아닙니다.

## 인용

인용이 필요하면 [CITATION.cff](CITATION.cff)를 사용하세요. GitHub 오른쪽의 "Cite this repository"에서도 같은 정보를 볼 수 있습니다.

## 라이선스

[MIT](LICENSE)
