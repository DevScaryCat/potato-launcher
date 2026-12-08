# tuberosum

**한국어** | [English](README.en.md) | [日本語](README.ja.md)

[![tests](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml/badge.svg)](https://github.com/DevScaryCat/tuberosum/actions/workflows/tests.yml)

감자를 수학으로 만드는 파이썬 라이브러리입니다.

![tuberosum harvest -n 40 --seed 0으로 만든 감자 40개](docs/img/harvest.jpg)

감자 모양은 파라미터 14개짜리 식 하나로 정하고, 표면의 울퉁불퉁함과 눈, 껍질 무늬는 그 위에 따로 얹습니다. 파라미터를 확률분포에서 샘플링하기 때문에 시드만 바꾸면 다른 감자가 나옵니다. 위 이미지는 `tuberosum harvest -n 40 --seed 0`으로 만든 40개입니다.

곡면이 자기 자신과 교차하지 않는 조건은 증명해 두었고, 감자를 만들 때마다 가우스-보네 정리 같은 것들이 실제 메쉬에서 성립하는지 검사합니다. 수식과 증명은 [docs/MATH.md](docs/MATH.md)에 있습니다.

## 예제

<img width="300" align="right" src="docs/img/russet.jpg" alt="russet, 시드 7">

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

`preset`에는 품종 이름을 넣습니다(`russet`, `yukon_gold`, `red`, `purple`, `fingerling`, `sumi`). 모양과 품종까지 전부 랜덤으로 뽑으려면 `PotatoParams.random(seed=7)`을 쓰면 됩니다.

CLI로 같은 걸 하려면:

```bash
tuberosum generate --variety russet --seed 7 -o russet.glb --png russet.png
```

## 설치

Python 3.10 이상, numpy, scipy가 필요합니다. PyPI에는 아직 안 올렸습니다.

```bash
pip install git+https://github.com/DevScaryCat/tuberosum.git
```

개발용으로 설치하려면:

```bash
git clone https://github.com/DevScaryCat/tuberosum.git
cd tuberosum
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
```

`examples/readme.py`로 README 애니메이션을 다시 만들 때는 ffmpeg도 필요합니다.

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

자주 쓰는 명령:

```bash
tuberosum generate --random --seed 7 --png potato.png       # 모양, 품종까지 전부 랜덤
tuberosum generate --shape spiral --seed 3 --stl spiral.stl  # 모양 지정, 3D 프린트용 STL
tuberosum harvest -n 24 --png harvest.png                    # 24개를 한 번에
```

`--detail 6`을 주면 메쉬가 4분의 1로 줄어서 훨씬 빨라집니다(기본값 7은 정점 163,842개). 출력은 GLB(`-o`), PLY, OBJ, STL, PNG, JSON을 지원하고 전체 옵션은 `tuberosum generate --help`로 볼 수 있습니다.

`harvest`는 감자마다 시드를 같이 출력합니다.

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

`read back as`는 곡면만 보고 다시 판정한 모양이고, `→`가 붙은 줄은 샘플링한 모양과 판정 결과가 다른 경우입니다. 같은 시드는 항상 같은 감자를 만들기 때문에 마음에 드는 감자만 따로 다시 만들 수 있습니다. 예를 들어 위의 8번(spiral, purple)은 이렇게 다시 만듭니다.

```bash
tuberosum generate --random --temperature inf --detail 6 --seed 684899372
```

이상한 감자가 나오면 명령어와 시드를 붙여서 이슈로 올려 주세요.

## 동작 원리

### 모양 공식

$$X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x$$

단위 구면 위의 점 $u$를 superquadric $|x|^p+y^2+z^2\le1$ 표면으로 옮겨 $(x,y,z)$를 얻고, $x$를 길이 방향 좌표로 써서 중심축 $\gamma$ 위의 단면에 $y,z$를 펼칩니다. 단면 크기는 너비 $W$, 두께 $T$에 윤곽 함수 $\hat m(x)$를 곱한 값입니다. $\hat m$은 르장드르 다항식 $P_1,P_2,P_3$의 계수로 달걀형, 방추형, 곤봉형 윤곽을 만들고, 잘록한 부분은 여기에 곱하는 항으로 넣었습니다. 중심축은 곡률과 휘는 방향을 주고 Bishop 프레임의 미분방정식을 풀어서 구하기 때문에 낫 모양이나 나선형으로 꼬인 감자도 같은 식으로 표현됩니다.

파라미터는 길이, 너비, 두께, 끝의 뭉툭함, 윤곽 계수 3개, 잘록한 곳의 개수와 깊이, 축이 휘는 정도와 방향 4개, 단면 비틀림을 합쳐 14개입니다. 이 값들만 바꿔서 국제감자센터(CIP)의 감자 모양 분류 17종을 전부 만들 수 있습니다.

| 눌린형<br><sub>compressed</sub> | 둥근형<br><sub>round</sub> | 달걀형<br><sub>ovoid</sub> | 거꿀달걀형<br><sub>obovoid</sub> | 타원형<br><sub>elliptic</sub> | 장타원형<br><sub>oblong</sub> |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/compressed.jpg" width="130"> | <img src="docs/img/shapes/round.jpg" width="130"> | <img src="docs/img/shapes/ovoid.jpg" width="130"> | <img src="docs/img/shapes/obovoid.jpg" width="130"> | <img src="docs/img/shapes/elliptic.jpg" width="130"> | <img src="docs/img/shapes/oblong.jpg" width="130"> |

| 긴 장타원형<br><sub>long_oblong</sub> | 길쭉형<br><sub>elongated</sub> | 납작형<br><sub>flattened</sub> | 곤봉형<br><sub>clavate</sub> | 콩팥형<br><sub>reniform</sub> | 방추형<br><sub>fusiform</sub> |
|:-:|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/long_oblong.jpg" width="130"> | <img src="docs/img/shapes/elongated.jpg" width="130"> | <img src="docs/img/shapes/flattened.jpg" width="130"> | <img src="docs/img/shapes/clavate.jpg" width="130"> | <img src="docs/img/shapes/reniform.jpg" width="130"> | <img src="docs/img/shapes/fusiform.jpg" width="130"> |

| 낫형<br><sub>falcate</sub> | 나선형<br><sub>spiral</sub> | 손가락형<br><sub>digitate</sub> | 아코디언형<br><sub>concertina</sub> | 혹형<br><sub>tuberosed</sub> |
|:-:|:-:|:-:|:-:|:-:|
| <img src="docs/img/shapes/falcate.jpg" width="130"> | <img src="docs/img/shapes/spiral.jpg" width="130"> | <img src="docs/img/shapes/digitate.jpg" width="130"> | <img src="docs/img/shapes/concertina.jpg" width="130"> | <img src="docs/img/shapes/tuberosed.jpg" width="130"> |

각 이미지는 해당 모양의 분포에서 샘플링한 감자이고, 라벨은 곡면만 보고 다시 판정한 결과입니다(`examples/atlas.py`).

곡면이 자기 자신과 교차하지 않도록 축의 곡률 $\kappa$와 단면 반지름 $r$에 조건을 걸었습니다. $\kappa r<1$이면 국소적으로 접히지 않고, 축 전체의 휨 $\beta$와 끝으로 갈수록 커지는 휨 $\sigma$가 $\beta+\sigma\le\pi/2$, $(\beta+2\sigma)W/2L<1$을 만족하면 전체적으로도 교차하지 않습니다([증명](docs/MATH.md#13-매장-정리)). 이 조건을 벗어나는 모양은 몸통을 256개 셀로 나눠 셀 쌍마다 검사하고, 실패하면 통과할 때까지 축을 조금씩 폅니다.

### 랜덤 샘플링

모양마다 평균 파라미터 $\theta_c$가 있고, 실제 감자는 그 주변에서 샘플링합니다. 길이와 비율은 로그정규분포로 흔들고, 17종을 섞는 비율 $\pi_c$는 흔한 모양이 자주 나오도록 정했습니다. 실측 데이터가 없어서 이 비율은 임의로 잡은 값입니다.

$$\mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma),\qquad \pi^{(T)}_c\propto\pi_c^{1/T}$$

$\Pi$는 위의 교차 검사를 통과할 때까지 축을 펴는 사영입니다. `--temperature`로 $T$를 정하는데, 1이면 원래 비율대로, `inf`면 17종이 같은 확률로 나옵니다. $T$를 올리면 모양 분포의 엔트로피가 단조증가합니다(MATH.md §1.8).

같은 모양이라도 감자마다 조금씩 다르게 나오도록 두 가지를 더 넣었습니다. 구면조화함수 $l=3,\dots,6$으로 만든 가우시안 랜덤 구면을 반지름에 곱하고, $\mathbb R^3$의 랜덤 벡터장(RKHS)을 따라 몸통 전체를 살짝 흘려보냅니다. 이 흐름은 미분동형사상이라서 곡면이 찢어지거나 교차하지 않습니다.

분포가 제대로 동작하는지는 모양 이름을 다시 판정해서 확인했습니다. 모양마다 16개씩 240개를 샘플링해 곡면만으로 판정했을 때 226개(94%)가 맞았고, 틀린 건 대부분 길이/너비 범위가 붙어 있는 이웃 모양끼리였습니다. digitate와 tuberosed는 혹 개수로 판정하기 때문에 이 실험에서는 뺐습니다.

### 표면 디테일

모양이 정해지면 나머지는 그 곡면 위에서 계산합니다.

- 울퉁불퉁함: 곡면 위에서 SPDE $(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W$를 풀어 얻은 Matérn 필드를 법선 방향으로 더합니다. 변위가 초점면을 넘지 않게 잘라서 곡면이 접히지 않습니다.
- 눈: 감자는 덩이줄기라서 눈이 잎차례처럼 황금각(137.5°) 나선을 따라 배열됩니다. 눈마다 측지 극좌표(log map)를 잡고 그 좌표로 오목한 부분을 파냅니다.
- 혹, 손가락: 눈 근처에서만 0이 아닌 벡터장의 흐름으로 부풀립니다.
- 껍질: russet 껍질의 그물 무늬는 표면이 많이 늘어난 곳일수록 균열이 많이 생기는 푸아송 과정과 보로노이 다이어그램으로 만들고, 피목은 블루 노이즈로 찍습니다.
- 텍스처 좌표: 감자를 구면으로 보내는 등각사상(conformal map)에서 얻습니다.

곡면 위의 미분 연산자는 intrinsic Delaunay 삼각분할 위에서 계산합니다. 길쭉한 감자에서 메쉬가 늘어나도 코탄젠트 가중치가 음수가 되지 않습니다.

### 검증

감자를 만들면 이런 로그가 나옵니다. 정수나 $4\pi$가 나와야 하는 값이 반올림 오차 범위를 벗어나면 버그입니다.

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

### 모핑

<p align="center"><img src="docs/img/morph.gif" width="480" alt="랜덤으로 뽑은 감자 8개 사이를 모핑하는 애니메이션"></p>

두 감자 사이를 보간할 때 길이와 비율은 로그 스케일에서, 휘는 방향은 원 위의 짧은 호를 따라 움직입니다. 잘록한 곳의 개수는 정수라서 깊이가 0이 되는 순간에만 바꿉니다.

랜덤 구면은 $g_t=\cos\frac{\pi t}{2}\,g_a+\sin\frac{\pi t}{2}\,g_b$로 보간합니다. 선형 보간을 하면 중간에서 분산이 절반이 돼서 감자가 눈에 띄게 매끈해지는데, 이렇게 하면 모든 프레임이 같은 분포를 따릅니다. 두 모양 사이 구간이 교차 검사를 항상 통과한다는 보장은 없어서(1200개 중 1개 실패) 프레임마다 다시 검사합니다. 위 GIF의 232프레임은 전부 통과했습니다.

## 시각화

`--view NAME` 옵션을 주면 감자 위에 필드 하나를 그린 이미지를 `--png` 파일 옆에 따로 저장합니다.

| conformal | umbilics | logmap | geodesic |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_conformal.jpg" width="200"> | <img src="docs/img/russet_umbilics.jpg" width="200"> | <img src="docs/img/russet_logmap.jpg" width="200"> | <img src="docs/img/russet_geodesic.jpg" width="200"> |

| morse | gauss | phyllotaxis | fracture |
|:-:|:-:|:-:|:-:|
| <img src="docs/img/russet_morse.jpg" width="200"> | <img src="docs/img/russet_gauss.jpg" width="200"> | <img src="docs/img/russet_phyllotaxis.jpg" width="200"> | <img src="docs/img/russet_fracture.jpg" width="200"> |

- `conformal`: 등각사상 격자 (정사각형이 크기만 바뀌고 모양은 유지됨)
- `umbilics`: 곡률선과 배꼽점 (배꼽점 인덱스의 합은 2)
- `logmap`: 눈마다 잡은 측지 극좌표
- `geodesic`: 꼭대기 눈에서 잰 측지 거리, 다른 눈들에서 그 눈까지의 측지선
- `morse`: 혹 높이의 등고선과 임계점 (극대 + 극소 - 안장점 = 2)
- `gauss`: 가우스 곡률과 곡률이 0인 곡선
- `phyllotaxis`: 눈을 잇는 황금각 나선
- `fracture`: 표면이 늘어난 정도와 그로 인한 균열

## 코드 구조

```text
src/tuberosum/
  morphospace.py    모양 공식, 교차 검사, 확률분포, CIP 모양 17종, 모양 판정
  random_fields.py  구면조화함수, 가우시안 랜덤 구면, 곡면 위 SPDE
  flow.py           RKHS 흐름, 혹과 손가락
  mesh.py           정이십면체 메쉬와 계층 구조
  dec.py            코탄젠트 라플라시안, heat method 거리, 주곡률
  intrinsic.py      intrinsic Delaunay 삼각분할
  connection.py     이산 접속, vector heat method, log map, 배꼽점
  skin.py           균열, 피목, 색
  conformal.py      구면 등각사상, 텍스처
  varieties.py      품종 프리셋
  potato.py         전체 파이프라인
  harvest.py        여러 개 샘플링해서 배치
  viz.py            시각화
  render.py         numpy 렌더러
  export.py         GLB, PLY, OBJ, STL 내보내기
  cli.py            CLI
examples/           README, 문서 이미지 생성 스크립트
docs/MATH.md        수학 문서
```

## 테스트

```bash
pytest
```

테스트는 125개이고 전체 실행에 몇 분 걸립니다. 대부분 위에서 설명한 성질을 직접 검사합니다. 곧은 감자의 길이와 너비가 정확히 $L$, $W$인지, 일부러 교차시킨 곡면을 교차 검사가 잡아내는지, 삼축 타원체에서 배꼽점이 정확히 4개 나오는지 같은 것들입니다.

## 알려진 문제

- 교차 검사는 메쉬 정점 기준입니다. 정점 사이 삼각형까지는 따로 보지 않습니다.
- 접히지 않는다는 보장은 큰 기복까지만 적용됩니다. 눈, 균열, 미세 기복은 변위가 곡률 반지름보다 훨씬 작다는 가정에 의존합니다.
- 모양 판정 기준은 직접 정한 것입니다. CIP 기준은 모양을 그림으로만 정의하고 있습니다.
- 길쭉한 품종은 메쉬 삼각형이 3배 정도 늘어나서 아주 좁은 눈 몇 개에 옅은 줄무늬가 남습니다.
- 품종 프리셋과 모양별 비율은 실측값이 아닙니다.

오차에 대한 자세한 내용은 [MATH.md §11](docs/MATH.md#11-한계)에 있습니다.

## 참고 문헌

전체 목록은 [MATH.md](docs/MATH.md#참고문헌)에 있습니다. 주로 참고한 것들:

- Gómez, R. (2006). *Guía para las caracterizaciones morfológicas básicas en colecciones de germoplasma de papa*. Centro Internacional de la Papa.
- Muinonen, K., Nousiainen, T., Fast, P., Lumme, K., Peltoniemi, J. I. (1996). Light scattering by Gaussian random particles. *JQSRT* 55(5).
- Lindgren, F., Rue, H., Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: the SPDE approach. *J. R. Stat. Soc. B* 73(4).
- Bobenko, A. I., Springborn, B. A. (2007). A discrete Laplace-Beltrami operator for simplicial surfaces. *Discrete Comput. Geom.* 38(4).
- Crane, K., Weischedel, C., Wardetzky, M. (2013). Geodesics in heat. *ACM TOG* 32(5).
- Sharp, N., Soliman, Y., Crane, K. (2019). Navigating intrinsic triangulations. *ACM TOG* 38(4).
- Sharp, N., Soliman, Y., Crane, K. (2019). The Vector Heat Method. *ACM TOG* 38(3).
- Kazhdan, M., Solomon, J., Ben-Chen, M. (2012). Can mean-curvature flow be modified to be non-singular? *Computer Graphics Forum* 31(5).
- Vogel, H. (1979). A better way to construct the sunflower head. *Math. Biosciences* 44.

## 라이선스

MIT

논문 등에 인용할 때는 저장소 오른쪽의 "Cite this repository"를 이용하면 됩니다.
