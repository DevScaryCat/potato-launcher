# Potato launcher의 수학

> 감자 한 알은 매개 구면 $S^2$에서 $\mathbb R^3$로 가는 **매장(embedding)** 하나와, 그 위에 얹힌 **장(field)** 들이다. 모양은 그 매장을 정하는 공식 $X_\theta$의 매개변수 θ 하나로 정해지고, 품종과 모양의 반은 θ 위의 확률법칙이다.

이 문서는 생성기의 모든 단계를 정의, 이산화, 성립하는 성질, 검증 방법의 순서로 적는다. "정확히 성립"이라고 쓴 문장은 부동소수점 반올림 범위 안에서 참이고, 모든 감자에서 다시 계산되어 `Potato.stats`에 남는다. "근사"라고 쓴 문장에는 오차의 크기를 함께 적는다. 코드와 이 문서가 어긋나면 그것은 버그다.

---

## 0. 표기와 이산화

**메쉬.** $M=(V,F)$는 닫힌 향이 있는 삼각형 메쉬다. 꼭짓점 $i$의 위치는 $x_i\in\mathbb R^3$, 면 $f$의 넓이는 $A_f$, 꼭짓점 $i$에서 면 $f$의 모서리각(corner angle)은 $\alpha_i^f$이다. $\Theta_i=\sum_f \alpha_i^f$로 둔다.

**코탄젠트 라플라시안 (Pinkall–Polthier 1993; Meyer et al. 2003).**

$$
L_{ij}=-\tfrac12(\cot\alpha_{ij}+\cot\beta_{ij})\quad (i\ne j),\qquad L_{ii}=-\sum_{j\ne i}L_{ij}.
$$

$L$은 대칭 양의 준정부호(PSD)이고 $L\mathbf 1=0$이다. 무게중심 집중 질량은 $m_i=\sum_{f\ni i}A_f/3$, $M=\operatorname{diag}(m)$이다. 이 약속에서 $-M^{-1}L$이 라플라스–벨트라미 연산자 $\Delta$를 근사한다.

**곡률.**

- 평균곡률: $Lx = 2HnM$에서 $H$를 읽는다. 바깥 법선 기준으로 볼록하면 $H>0$이다.
- 가우스 곡률: 적분형 각결손 $K_i=2\pi-\Theta_i$.
- 윌모어 에너지: $W=\sum_i H_i^2 m_i$.

**다중해상도.** 정이십면체를 $\ell$번 4분할해 단위구면으로 투영한 $S^2_\ell$은 $|V_\ell|=10\cdot4^\ell+2$개의 꼭짓점을 갖는다 (레벨 7이면 163,842개).

- 계층은 **포개져 있다**: $V_\ell\subset V_{\ell+1}$이고 번호도 같다.
- 연장 연산자 $P_{\ell\to\ell+1}$은 새 꼭짓점(부모 모서리의 중점)에 두 끝값의 평균을 준다. 즉 거친 삼각분할 위 조각별 선형(PL) 보간을 그대로 평가한다.
- 그래서 비싼 장은 레벨 5–6에서 계산하고 연장한다. 레벨 5에서 계산한 PL 함수는 레벨 7에서도 **같은 함수**이므로, 레벨 5에서 센 임계점은 그대로 유효하다.

모든 장은 $S^2$ 위의 함수로 정의되고 꼭짓점 번호로 당겨진다. 감자 자체는 조각별 선형 사상 $X:S^2_7\to\mathbb R^3$이다.

### 0.1 내재적 들로네 삼각분할과 이산 최대원리

**문제.** 코탄 가중치 $w_{ij}=\tfrac12(\cot\alpha_{ij}+\cot\beta_{ij})=\tfrac12\sin(\alpha_{ij}+\beta_{ij})/(\sin\alpha_{ij}\sin\beta_{ij})$는 마주 보는 두 각의 합이 $\pi$를 넘는 모서리에서 음수다. 그러면 $M+tL$과 $\kappa^2M+L$은 더 이상 M-행렬이 아니다.

- 열핵 $(M+tL)^{-1}\delta_p$가 음수 값을 갖는다. 이산 최대원리가 깨진다.
- 열 방법(§4.3)은 $\nabla u$의 방향만 쓰는데, 음의 열은 $u$와 거리 사이의 단조 관계를 깨서 측지 거리가 틀어진다.
- 음적 평활화가 진동(ringing)한다.

구면 매개화가 늘어나면 이런 모서리가 생긴다. 축 방향으로 약 3배 늘어난 fingerling은 레벨 6 모서리 122,880개 중 27,717개의 가중치가 음수다.

**계량은 삼각분할보다 먼저다.** 모서리 길이 $\ell:E\to\mathbb R_{>0}$는 조각별 평평한 계량, 곧 꼭짓점에만 원뿔 특이점이 있는 평평한 계량을 정한다. 같은 계량을 다른 측지 삼각분할로 쪼갤 수 있다. **내재적 뒤집기**는 모서리 $ab$를 공유하는 두 삼각형 $(a,b,c)$, $(b,a,d)$를 평면에 펼치고, 대각선 길이 $\ell_{cd}=|c-d|$를 재어 $ab$를 $cd$로 바꾼다. 원뿔각 $\Theta_i$, 넓이, 측지선은 그대로다. 바뀌는 것은 계량을 쪼개는 방식뿐이다.

**정리 (Indermitte–Liebling–Troyanov–Clémençon 2001; Bobenko–Springborn 2007).** 들로네 조건 $\cot\alpha_{ij}+\cot\beta_{ij}\ge0$을 어기는 모서리를 하나씩 뒤집으면 유한 번 안에 끝난다. 결과는 그 계량의 **내재적 들로네 삼각분할**이다. 그 위의 코탄 라플라시안(들로네 라플라시안)은 모든 가중치가 $w_{ij}\ge0$이다. 공원(cocircular) 배치로 들로네 삼각분할이 여럿이어도 이 라플라시안은 하나로 정해진다.

**따름정리 (이산 최대원리).** $w_{ij}\ge0$, $t>0$이면 $A=M+tL$의 비대각 성분은 $-tw_{ij}\le0$이고 대각 성분은 $m_i+t\sum_jw_{ij}$이다. 곧 $A$는 엄격 대각지배 Z-행렬, 따라서 비특이 M-행렬이고 $A^{-1}$의 모든 성분이 $\ge0$이다. 또 $L\mathbf 1=0$이므로 $A^{-1}M\mathbf 1=\mathbf 1$이다. 그래서

$$u=(M+tL)^{-1}Mf\quad\Longrightarrow\quad u_i=\sum_jP_{ij}f_j,\qquad P_{ij}\ge0,\quad \sum_jP_{ij}=1 .$$

음적 열 한 단계는 $f$ 값들의 볼록 결합이므로 $\min f\le u\le\max f$이다. 같은 이유로 열핵과 마테른 연산자 $K=\kappa^2M+L$의 역은 성분별로 양수다. $\square$

**방향 표지 (signposts; Sharp–Soliman–Crane 2019).** 뒤집은 뒤에도 접벡터를 원래 메쉬의 각도 차트로 읽을 수 있어야 한다. 눈 차트의 기준 방향 $\nabla t$가 그런 예다. 반모서리 $i\to j$마다 §4.1의 늘인 방향각 $\theta_{ij}$를 저장한다. 뒤집기는 원뿔각을 보존하므로 차트도 그대로다. 모서리 $ab$를 $cd$로 뒤집으면 새 반모서리의 방향각은 다음과 같다.

$$\theta_{cd}=\theta_{ca}+\tfrac{2\pi}{\Theta_c}\angle acd,\qquad \theta_{dc}=\theta_{db}+\tfrac{2\pi}{\Theta_d}\angle bdc .$$

$\angle acd$와 $\angle bdc$는 새 삼각형의 모서리각이다.

- 살아남은 반모서리의 방향각은 바뀌지 않는다.
- 내재적 반모서리에서 $\rho_{ij}=\theta_{ji}+\pi-\theta_{ij}$를 다시 읽으면 §4의 접속, 벡터 열 방법, 지수 공식이 그대로 돈다.
- 홀로노미 합 $\sum_fK_f=\sum_i(2\pi-\Theta_i)$는 원뿔각에만 의존하므로 뒤집은 뒤에도 정확하다.

**국소 패치.** 눈 차트는 가장 고운 레벨 7(163,842 꼭짓점)에서 잡아야 한다. 레벨 7 전체에 벡터 열 방법을 쓰면 인수분해에 7.6 s, 눈마다 3.3 s가 든다. 대신 눈마다 측지 원판(레벨 6 열 거리로 고른, 반지름 $1.6r+2h$ 안의 면들)을 잘라 레벨 7의 내재적 삼각분할을 물려받는다.

- 패치 경계 모서리는 뒤집지 않고, 안쪽만 들로네로 만든다.
- 경계 반모서리는 바깥 짝의 방향각을 따로 저장한다. 그래서 경계에서도 $\rho$가 정의된다.
- 열 방법과 벡터 열 방법은 경계에서 자유(노이만) 조건으로 푼다. $t=h^2$이면 확산 길이 $\sqrt t\approx h$가 패치 여백보다 훨씬 짧다. 그래서 경계 효과는 버리는 바깥 띠에 갇힌다.
- fingerling의 눈 11개와 기부 흉터를 합쳐 약 1.1 s다.

**수치** (`tests/test_intrinsic.py`).

| 시험 | 바깥 코탄 연산자 | 내재적 들로네 |
|---|---|---|
| 짜부라진 단위구면(레벨 5, 극 쪽 3배 압축)의 음수 가중치 모서리 | 1000개 이상 | 0 |
| 같은 메쉬의 열핵 최솟값 | ≈ −0.02 | ≥ −10⁻¹⁵ |
| 열 방법 측지 거리의 평균 상대오차 | 53 % | 0.9 % |
| 단위구면 패치 로그 사상: 각 오차 중앙값, 반지름 상대오차 | — | 1.6°, 1.4 % |

- 뒤집기 뒤에도 원뿔각은 $10^{-10}$, 넓이는 상대오차 $10^{-12}$ 안에서 같다.
- fingerling 레벨 7 전체(163,842 꼭짓점)에서는 음수 가중치 모서리가 116,738개이고, 118,373번 뒤집어 들로네가 된다. 약 2 s가 걸린다.
- 삼각형 넓이는 바늘 모양 삼각형에서도 안정한 카한(Kahan)의 헤론 공식으로 잰다.
- 법선, 평균곡률 벡터 $Lx=2HnM$, 부피, 윌모어 에너지는 매장에 의존하므로 바깥 메쉬에서 계산한다. `IntrinsicOperators`는 이들에 `NotImplementedError`를 낸다.

---

## 1. 형태 공식

감자의 모양은 매개변수 $\theta\in\Theta$ 하나로 정해지는 명시적 사상 $X_\theta:S^2\to\mathbb R^3$이다. 우리가 떠올리는 감자 $\theta_0$에서 성분을 움직이면 같은 식이 국제감자센터(CIP)의 모양 17가지를 모두 만든다.

$$
X_\theta(u)=\gamma(s)+\hat m(x)\,R_{\tau(x)}\Big(\tfrac W2\,y\,N_1(s)+\tfrac T2\,z\,N_2(s)\Big),\qquad s=\tfrac L2\,x .
$$

| 기호 | `Shape` 필드 | 뜻 |
|---|---|---|
| $L$ | `length` | 축의 호의 길이 (mm) |
| $W/L$ | `width_ratio` | 너비. 가장 넓은 단면의 너비가 정확히 $W$이다 |
| $T/W$ | `flatness` | 단면의 두 지름의 비, $\le1$ |
| $p$ | `bluntness` | 끝의 모양, $p\ge2$ |
| $\varepsilon,\ \zeta,\ \chi$ | `egg`, `spindle`, `club` | 윤곽의 르장드르 계수 |
| $k,\ \delta$ | `necks`, `neck_depth` | 잘록한 곳의 수와 상대 깊이 |
| $\beta,\ \sigma$ | `bend`, `sickle` | 축의 고른 굽음, 정단 쪽으로 커지는 굽음 (rad) |
| $\omega,\ \psi_0$ | `coil`, `plane` | 굽는 면이 축을 따라 도는 양, 처음 방향 |
| $\Delta\tau$ | `twist` | 단면이 축을 따라 도는 양 |

$\theta_0$ (`CANONICAL`)은 $L=90$, $W/L=0.68$, $T/W=0.85$, $p=2.3$, $\varepsilon=0.05$, $\beta=0.08$, $\Delta\tau=0.1$이고 나머지는 0이다. 곡면에서 다시 읽으면(§1.7) 타원형이다.

### 1.1 매개 구면에서 단면 좌표로

방향 $u\in S^2$마다 $t_p(u)>0$을 다음 식의 해로 둔다. 초이차 입체 $K_p=\{|x|^p+y^2+z^2\le1\}$ (Barr 1981)의 반경 함수다.

$$|t\,u_1|^p+t^2(u_2^2+u_3^2)=1,\qquad p\ge2.$$

$g(t)=|u_1|^pt^p+(u_2^2+u_3^2)t^2-1$은 $t>0$에서 볼록이고 증가한다. 그래서 $t=1$에서 시작한 뉴턴법은 첫 단계 뒤 위쪽에서 단조·2차 수렴한다. $p=2$면 구면이고, $p>2$면 장축의 두 끝이 각진다.

$$\xi(u)=t_p(u)\,G(u)\,u,\qquad (x,y,z)=c\,(\xi-\mu e_1),\qquad c=\frac{2}{\max\xi_1-\min\xi_1},\quad \mu=\tfrac12(\max\xi_1+\min\xi_1).$$

- $G>0$은 §1.4의 무작위 구면이다. 공식만 볼 때는 $G\equiv1$이다.
- 재정규화 덕분에 언제나 $x\in[-1,1]$이고, 기부가 $x=-1$, 정단이 $x=+1$이다.
- $u\mapsto\xi(u)$는 별 모양 곡면의 반경 사상이라 단사다.

**윤곽.** $\rho_p(x)=(1-|x|^p)^{1/2}$는 $K_p$의 단면 $x$의 반지름이다.

$$m(x)=e^{\varepsilon P_1(x)+\zeta P_2(x)+\chi P_3(x)}\Big(1-\delta\cos^2\tfrac{(k+1)\pi(1+x)}{2}\Big),\qquad \hat m=\frac{m}{\max_{[-1,1]}m\rho_p}.$$

- $P_1,P_2,P_3$는 $[-1,1]$에서 서로 직교하는 르장드르 다항식이다. 그래서 세 계수가 서로 다른 변형을 맡는다.
  - $\varepsilon>0$이면 정단 쪽이 넓은 거꿀달걀, $\varepsilon<0$이면 기부 쪽이 넓은 달걀이다.
  - $\zeta<0$이면 두 끝이 뾰족해지고(방추), $\zeta>0$이면 어깨가 각진다.
  - $\chi<0$을 $\varepsilon>0$과 함께 쓰면 가장 넓은 단면이 정단 쪽으로 가고 기부가 손잡이처럼 가늘어진다(곤봉).
- $\cos^2$ 인자는 $x_j=2j/(k+1)-1$ ($j=1,\dots,k$)에 상대 깊이 $\delta$인 잘록한 곳 $k$개를 두어, 몸을 같은 마디 $k+1$개로 나눈다(아코디언). 이 인자는 양 끝 $x=\pm1$에서도 $1-\delta$가 되지만 그곳은 $\rho_p=0$이라 영향이 없다.
- 정규화 $\max\hat m\rho_p=1$ 때문에 $G\equiv1$인 곧은 몸의 너비는 정확히 $W$이고 축의 길이는 정확히 $L$이다 (`test_width_and_length_are_exact`). 최댓값은 4001점 격자에서 잰다.

**비틀림.** $R_\tau$는 법평면 $(N_1,N_2)$ 안의 회전이고 $\tau(x)=\tfrac12\Delta\tau\,x$이다. 납작한 단면($T<W$)에서 보인다.

### 1.2 중심축과 Bishop 프레임

축 $\gamma$는 호의 길이가 $L$인 곡선이다. 프레네 틀은 곡률이 0인 곳, 곧 곧은 축에서 정의되지 않는다. 그래서 평행이동 틀인 비숍 틀 $(T,N_1,N_2)$로 쓴다 (Bishop 1975).

$$\gamma'=T,\quad T'=k_1N_1+k_2N_2,\quad N_1'=-k_1T,\quad N_2'=-k_2T,\qquad k_1+ik_2=\kappa(\hat s)\,e^{i\psi(\hat s)},$$

$$\kappa=\frac{\beta+\sigma(1+\hat s)}{L},\qquad \psi=\psi_0+\tfrac12\,\omega\,\hat s,\qquad \hat s=\frac{2s}{L}\in[-1,1].$$

- 총곡률은 $\int\kappa\,ds=\beta+\sigma$이다.
- $\sigma=\omega=0$이면 곡률이 일정한 평면 곡선, 곧 원호다(콩팥형). 반지름 $R=L/\beta$에서 현의 길이 $2R\sin(\beta/2)$가 $10^{-10}$까지 맞는다 (`test_circle_from_its_natural_equation`).
- $\sigma>0$이면 곡률이 호의 길이에 대해 일차로 늘어나는 오일러 나선(클로소이드)이다(낫형).
- $\omega\ne0$이면 곡률 벡터가 돈다. 프레네 곡률은 $\kappa$, 비틀림은 $\psi'=\omega/L$이다. $\sigma=0$이면 둘 다 상수이므로 랑크레 정리에 따라 축은 원기둥 나선이다(나선형; `test_lancret_constant_curvature_and_torsion_is_a_helix`).

**적분: SE(3) 위의 리 군 방법.** 틀 $R=[T\,N_1\,N_2]$는 $R'=R\,\widehat w$를 따른다. $w=(0,-k_2,k_1)$는 몸 좌표의 각속도이고 $\widehat w$는 그 반대칭 행렬이다. 한 단계 동안 $w$를 중점 값으로 고정하면 해는 SE(3)의 지수사상, 곧 정확한 나선 호다. $\Omega=h\widehat w$, $\vartheta=|h\,w|$로 두면 다음과 같다 (로드리게스 공식).

$$R_{i+1}=R_i\big(I+A\Omega+B\Omega^2\big),\qquad \gamma_{i+1}=\gamma_i+h\,R_i\big(I+B\Omega+C\Omega^2\big)e_1,$$

$$A=\frac{\sin\vartheta}{\vartheta},\qquad B=\frac{1-\cos\vartheta}{\vartheta^2},\qquad C=\frac{\vartheta-\sin\vartheta}{\vartheta^3}.$$

- 중점 곡률이라 2차 정확도이고, 회전은 반올림 오차 안에서 정확히 $SO(3)$에 머문다 (Iserles et al. 2000).
- 축의 가운데 $s=0$에서 $R=I$, $\gamma=0$으로 시작해 양쪽으로 1025점을 적분한다. 그래서 감자의 가운데가 원점이고 그곳의 접선이 $e_1$이다.
- 틀의 직교성과 평행성은 `test_bishop_frame_is_orthonormal_and_parallel`이 확인한다.

### 1.3 매장 정리

공식이 몰입이고 단사인지, 곧 곡면이 스스로를 뚫지 않는지를 θ마다 판정한다.

$\Phi(x,y,z)=\gamma(s)+\hat m(x)R_{\tau(x)}\big(\tfrac W2yN_1+\tfrac T2zN_2\big)$로 두면 $X_\theta=\Phi\circ\xi$이다 (재정규화는 생략). 단면 $s$에서 축까지 가장 먼 거리를 $r(s)$, 곡률 벡터를 $\mathbf k=k_1N_1+k_2N_2$라 하자. 단면 위의 점 $\gamma(s)+v$ ($v\perp T$)를 $s$로 미분하면 다음과 같다.

$$\frac{d}{ds}\big(\gamma+v_1N_1+v_2N_2\big)=\big(1-\langle\mathbf k,v\rangle\big)T+v_1'N_1+v_2'N_2 .$$

$\kappa r<1$이면 $T$ 성분은 $1-\kappa|v|>0$ 이상이라 사라지지 않는다. 단면 안에서 $\Phi$는 양의 배율과 회전의 합성이므로 단사 몰입이다. 그래서 $\kappa r<1$이면 $X_\theta$는 몰입이다. 남은 것은 멀리 떨어진 두 단면이 만나지 않는다는 것이다.

**보조정리.** $s<t$이고 $\Theta=\int_s^t\kappa\le\pi/2$라 하자. $v\perp\gamma'(s)$, $w\perp\gamma'(t)$, $|w|\max_{[s,t]}\kappa<1$이면 $\gamma(s)+v\ne\gamma(t)+w$이다.

*증명.* $e=\gamma'(s)$, $F(u)=\int_s^u\kappa$, $\kappa_{\max}=\max_{[s,t]}\kappa$로 두자. 접선 $\gamma'(u)$와 $e$의 각은 $F(u)\le\Theta\le\pi/2$를 넘지 않는다. 또 $dF=\kappa\,du\le\kappa_{\max}du$이다. 그래서

$$\langle\gamma(t)-\gamma(s),e\rangle\ \ge\ \int_s^t\cos F(u)\,du\ \ge\ \int_0^\Theta\cos F\,\frac{dF}{\kappa_{\max}}=\frac{\sin\Theta}{\kappa_{\max}} .$$

한편 $\langle v,e\rangle=0$이다. 또 $w\perp\gamma'(t)$이고 $\angle(\gamma'(t),e)\le\Theta$이므로 $|\langle w,e\rangle|\le|w|\sin\Theta$이다. 따라서 두 점의 $e$ 성분의 차는 $\sin\Theta\,(1/\kappa_{\max}-|w|)>0$ 이상이다. $\Theta=0$이면 $[s,t]$에서 축이 곧아서 차가 $t-s>0$이다. $\square$

**정리 (매장).** $\kappa r<1$이고 모든 쌍 $s<t$가 다음 둘 중 하나를 만족하면 $X_\theta$는 $S^2$의 $C^2$ 매장이다.

- **공 검사**: $|\gamma(s)-\gamma(t)|>r(s)+r(t)$.
- **국소 검사**: $\int_s^t\kappa\le\pi/2$이고 $\min\big(r(s),r(t)\big)\max_{[s,t]}\kappa<1$.

*증명.* 같은 단면의 두 점은 단면 안의 단사성으로 갈린다. 다른 단면의 두 점이 공 검사를 통과하면 둘은 서로소인 공 $B(\gamma(s),r(s))$, $B(\gamma(t),r(t))$에 있다. 국소 검사를 통과하면, 반지름이 작은 쪽의 점을 $w$로 두고(필요하면 곡선의 방향을 뒤집어 $s,t$의 역할을 바꾼다) 보조정리를 쓴다. $\square$

반지름이 일정한 관에 대해서는 고전 결과가 있다. 관의 반지름이 곡선의 두께 $\Delta[\gamma]=\min(1/\kappa_{\max},\ \tfrac12\,\mathrm{dcsd})$보다 작으면 관은 매장이다 (Litherland–Simon–Durumeric–Rawdon 1999; Gonzalez–Maddocks 1999). dcsd는 이중 임계 자기거리다. 감자는 단면마다 반지름이 달라서 위처럼 쌍마다 판정한다.

**따름정리 (닫힌 꼴).** $G\equiv1$이면 $r\le W/2$이고 $\kappa_{\max}=(\beta+2\sigma)/L$이다. 따라서 다음 두 조건이면 모든 쌍이 국소 검사를 통과해 매장이다 (`test_closed_form_corollary`).

$$\beta+\sigma\le\frac\pi2,\qquad \frac{(\beta+2\sigma)\,W}{2L}<1 .$$

콩팥형($\beta=1.5$)까지는 따름정리로 충분하다. 나선형($\beta=4.4$)은 공 검사가 있어야 인증된다.

**인증서** (`certify`). 축을 256칸으로 나눈다.

- 칸 $j$의 $r_j$는 축 좌표가 그 칸에 드는 곡면 점들의 $\rho$ 가운데 최댓값이다. $\kappa_j$는 칸 양 끝의 $\kappa$ 중 큰 값이다. $\kappa$가 $\hat s$의 일차식이라 칸 위의 최댓값은 끝에서 나온다.
- 칸의 단면들은 칸 가운데를 중심으로 반지름 $r_j+h$인 공에 들어간다. $h$는 칸 길이의 절반이고, $|\gamma(s)-\gamma(s_j)|\le|s-s_j|\le h$이기 때문이다. 그래서 부풀린 반지름으로 한 공 검사는 두 칸의 모든 점 쌍을 덮는다.
- 국소 검사는 칸 $i$의 시작부터 칸 $j$의 끝까지의 $\int\kappa$와 $\max\kappa$로 한다.
- $\binom{256}{2}=32{,}640$쌍을 모두 본다. 공 검사가 필요했던 쌍 가운데 가장 작은 여유를 `min_clearance`로 남긴다.

17가지 모양의 평균은 모두 인증되고, 감은 수로 확인해도 겹침이 없다. 점이 곡면 안이면 감은 수가 1, 밖이면 0이다 (`test_every_cip_shape_is_certified_and_embedded`). 거꾸로 축이 $2\pi$를 넘게 감기면 인증되지 않고, 실제로 감은 수가 2인 점이 생긴다 (`test_the_certificate_catches_a_self_intersection`). 감은 수는 판 오스테롬–스트라케(1983)의 입체각 공식으로 잰다.

### 1.4 가우스 무작위 구면 (Muinonen et al. 1996)

소행성과 먼지 알갱이의 "감자 모양"을 기술하는 표준 모형이다. 여기서는 공식 위의 불규칙성을 맡는다.

$$
G(u)=\exp\!\big(\sigma_G\,g(u)-\tfrac{\sigma_G^2}{2}\big),\qquad
g=\sum_{l=3}^{6}\sum_{m=-l}^{l}a_{lm}Y_{lm},\qquad
a_{lm}\sim\mathcal N\!\Big(0,\tfrac{4\pi c_l}{2l+1}\Big),\quad c_l\propto l^{-4},\ \sum_l c_l=1.
$$

- 덧셈정리 $\sum_m Y_{lm}(u)^2=(2l+1)/4\pi$에 의해 모든 $u$에서 $\operatorname{Var}g(u)=\sum_l c_l=1$이다. 따라서 $g$는 단위분산의 등방 가우스장이고, 로그정규 꼴 덕분에 $G>0$이며 $\mathbb E\,G=1$이다.
- $Y_{lm}$은 실수 정규직교 구면조화함수로, 연관 르장드르 함수의 3항 점화식으로 계산한다 (레벨 5 구적에서 그람 행렬 오차 $<0.02$).

**왜 $l\ge3$인가.** 로그 반경을 구면조화함수로 전개하면 $l=0$은 크기이고 재정규화가 지운다. $l=1$은 1차 근사에서 평행이동이다. $l=2$는 사중극, 곧 1차 근사에서 타원체로의 변형(세 축의 비와 방향)이다. 그런데 축의 비는 θ의 $W/L$, $T/W$가 이미 정한다. $l=2$를 $G$에 남기면 $(\theta,G)$가 같은 변형을 두 번 매개하므로 식별할 수 없고, 모양의 반 사이 경계가 흐려진다.

- $c_l\propto l^{-4}$로 $l=2,\dots,6$을 쓰면 분산의 77 %가 $l=2$에 있다. $\sigma_G=0.06$에서 잰 길이/너비 비가 개체마다 ±8 %(표준편차) 흔들렸다. 일반형 한 반의 폭과 같은 크기다.
- $l=3,\dots,6$만 남기고, $l\ge3$의 진폭이 그대로가 되도록 $\sigma_G=0.03$으로 두면 ±3 %로 준다.
- 그래서 비율은 θ의 법칙(§1.6)이 맡고 $G$는 불규칙성만 맡는다.

**$G$ 아래의 매장.** 사영(§1.6)은 $G$의 몫으로 반지름에 여유 $1+3\sigma_G$를 둔다. 뽑힌 $G$가 그보다 크게 부풀리면, 같은 이분법을 $G$를 곱한 곡면 자체의 인증서에 다시 쓴다 (`embed_certified`). 곧은 축($\beta=\sigma=0$)은 $\kappa=0$이라 모든 쌍이 국소 검사를 통과하므로, 이분법은 언제나 인증된 곡면에서 끝난다. 그래서 파이프라인이 내보내는 감자는 모두 인증된 매장이다 (`test_the_surface_itself_is_certified_whatever_the_random_sphere`).

### 1.5 RKHS 벡터장의 흐름

감자 전체의 비대칭은 법선 방향 변위로 만들지 않는다. 법선 변위는 도달거리(reach)를 넘으면 자기교차하기 때문이다. 대신 ℝ³ 전체의 매끈한 흐름으로 만든다.

$$
\frac{d}{dt}\varphi_t(x)=v(\varphi_t(x)),\quad \varphi_0=\mathrm{id},\qquad
v(x)=\sum_k e^{-|x-c_k|^2/2w^2}\,\beta_k,\quad \beta_k\sim\mathcal N(0,I_3).
$$

$v$는 가우스 커널 RKHS의 무작위 원소다. 중심 $c_k$는 지터를 준 격자이고, 감자 표면에서의 RMS 속력이 `warp`$\cdot L$이 되도록 크기를 맞춘다. LDDMM(Beg et al. 2005)과 같은 구성을 생성 목적으로 쓴 것이다.

**정리.** $v\in C^1$이고 $Dv$가 유계이면 $\varphi_t$는 $C^1$ 미분동형사상이다.

- 존재와 유일성은 피카르–린델뢰프 정리, 역사상은 $\varphi_t^{-1}=\varphi_{-t}$에서 나온다.
- 리우빌 공식: $\det D\varphi_t(x)=\exp\int_0^t(\operatorname{div}v)(\varphi_s(x))\,ds>0$.
- 따라서 매장된 구면의 상은 다시 매장된 구면이다. 자기교차가 없고 종수가 보존된다. 인증된 $X_\theta$는 흐른 뒤에도 매장이다.

**이산화.** 고전적 RK4를 쓰고, 단계 수는 $h\Lambda\le\tfrac14$가 되도록 고른다. $\Lambda$는 표본점에서 중심차분으로 추정한 $\max\|Dv\|_2$에 1.25를 곱한 값이다. 이 조건이면 RK4 한 단계의 증분 $\tfrac h6(k_1+2k_2+2k_3+k_4)$의 립시츠 상수가 다음과 같다.

$$
\le\tfrac{h\Lambda}{6}\big(1+2(1+\tfrac{h\Lambda}2)+2(1+\tfrac{h\Lambda}2+\tfrac{h^2\Lambda^2}4)+(1+h\Lambda+\dots)\big)\approx1.14\,h\Lambda\le0.29<1 .
$$

그래서 각 단계는 항등사상의 축약 섭동이 되고, 쌍립시츠·단사다. 엄밀성은 $\Lambda$가 쓸린 영역에서 $\|Dv\|$의 상계라는 가정에 달려 있다 (표본 추정치).

**검증** (`tests/test_random_flow.py`)
- 격자점에서 $\det D\varphi>0$.
- $v$로 흐른 뒤 $-v$로 되돌린 왕복 오차 $<10^{-6}$.

### 1.6 품종과 모양의 확률분포

품종 하나, 또는 CIP 모양의 반 하나는 Θ 위의 확률법칙이다. 평균 $\bar\theta$ 둘레에서 자연좌표로 흔든다. $v$는 퍼짐이고 $g_0,\dots,g_{13}\sim\mathcal N(0,1)$은 독립이다 (`sample`).

| 성분 | 법칙 |
|---|---|
| $L$, $W/L$, $T/W$ | $\bar L\,e^{0.10vg_0}$, $\ \overline{W/L}\,e^{0.06vg_1}$, $\ \min\big(1,\overline{T/W}\,e^{0.06vg_2}\big)$ (로그정규) |
| $p$ | $2+(\bar p-2)\,e^{0.25vg_3}$ |
| $\varepsilon,\ \zeta,\ \chi$ | $\bar\varepsilon+0.06vg_4$, $\ \bar\zeta+0.05vg_5$, $\ \bar\chi+0.03vg_6$ |
| $\delta,\ \sigma$ | $\bar\delta\,e^{0.15vg_7}$, $\ \bar\sigma\,e^{0.3vg_{10}}$ |
| $\beta$ | $\big|\bar\beta(1+0.2vg_8)+0.04vg_9\big|$ |
| $\omega,\ \Delta\tau$ | $h\,\bar\omega(1+0.15vg_{11})$, $\ h\,\overline{\Delta\tau}(1+0.5vg_{12})$, 손잡이 $h=\pm1$은 반반 |
| $\psi_0$ | $\bar\psi_0+\{0\ \text{또는}\ \pi\}+0.15vg_{13}$: 굽는 쪽도 반반 |

그다음 허용집합으로 사영한다 (`project`). 상자 제약($W/L\in[0.05,2]$, $T/W\in[0.2,1]$, $p\ge2$, $\delta\in[0,0.9]$)을 먼저 자르고, 축을 필요한 만큼만 편다.

$$\Pi(\theta)=\theta\big|_{(\beta,\sigma)\,\to\,(\lambda^*\beta,\,\lambda^*\sigma)},\qquad \lambda^*=\max\{\lambda\in[0,1]:\ (\lambda\beta,\lambda\sigma)\ \text{가 인증됨}\}.$$

곧은 모양은 언제나 허용되므로 $\lambda^*$가 잘 정의되고, 이분법 14단계로 찾는다 (`test_projection_straightens_only_as_much_as_needed`). 한 반의 법칙과 섞은 바구니의 법칙은 다음과 같다.

$$\theta\sim\Pi_*\,\mathcal N_{\rm nat}(\bar\theta,\Sigma),\qquad \mu=\sum_c\pi_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma).$$

혼합 비율 $\pi_c$ (`MIXTURE`)는 흔한 모양이 흔하게 나오도록 정한 예시이고 측정값이 아니다. 품종 프리셋(`varieties.py`)도 같은 꼴의 법칙이며, 평균만 품종의 것이다.

**CIP 모양 17가지** (Gómez 2006). 일반형 8가지와 특이형 9가지를 Θ의 점 $\theta_c$로 둔다 (`SHAPES`; 적지 않은 성분은 0).

| 반 | CIP | $L$ | $W/L$ | $T/W$ | $p$ | 그 밖의 성분 |
|---|---|---|---|---|---|---|
| 눌린형 | compressed | 60 | 1.14 | 0.80 | 2.15 | — |
| 둥근형 | round | 72 | 0.95 | 0.88 | 2.1 | — |
| 달걀형 | ovoid | 84 | 0.74 | 0.86 | 2.1 | ε = -0.26, β = 0.04 |
| 거꿀달걀형 | obovoid | 84 | 0.74 | 0.86 | 2.1 | ε = 0.26, β = 0.04 |
| 타원형 | elliptic | 88 | 0.70 | 0.84 | 2.1 | ε = 0.03, β = 0.05 |
| 장타원형 | oblong | 100 | 0.56 | 0.84 | 2.9 | ε = 0.03, ζ = 0.06, β = 0.06 |
| 긴 장타원형 | long-oblong | 116 | 0.44 | 0.86 | 3 | ε = 0.03, ζ = 0.05, β = 0.08 |
| 길쭉형 | elongated | 126 | 0.30 | 0.88 | 2.6 | ε = 0.04, β = 0.12 |
| 납작형 | flattened | 80 | 0.86 | 0.46 | 2.3 | ε = 0.04 |
| 곤봉형 | clavate | 108 | 0.50 | 0.90 | 2.3 | ε = 0.55, χ = -0.3, β = 0.1 |
| 콩팥형 | reniform | 100 | 0.50 | 0.82 | 2.6 | ε = 0.04, β = 1.5 |
| 방추형 | fusiform | 116 | 0.40 | 0.90 | 2 | ζ = -0.55, β = 0.1 |
| 낫형 | falcate | 122 | 0.30 | 0.90 | 2.2 | ε = 0.06, β = 0.25, σ = 0.9 |
| 나선형 | spiral | 130 | 0.26 | 0.80 | 2.3 | β = 4.4, ω = 2.6, Δτ = 1.2 |
| 손가락형 | digitate | 96 | 0.62 | 0.84 | 2.3 | ε = 0.05, β = 0.06, 손가락 = 4 |
| 아코디언형 | concertina | 120 | 0.42 | 0.90 | 3 | k = 2, δ = 0.3, β = 0.08 |
| 혹형 | tuberosed | 90 | 0.70 | 0.86 | 2.2 | ε = 0.04, β = 0.06, 혹 = 1 |

손가락형과 혹형의 몸통은 평범한 타원형이고, 손가락과 혹은 §5의 2차 성장이 붙인다.

### 1.7 곡면에서 모양 판정하기

모양의 이름은 곡면의 점만 보고 붙인다 (`descriptors`, `classify`). θ는 쓰지 않으므로, 무작위 구면과 미분동형사상과 기복을 거친 곡면에도 같은 방법이 통한다.

- **고리와 단면.** 축 좌표 $x$를 40칸으로 나누고 칸마다 점들의 무게중심 $C_k$를 잡는다. 중심 곡선의 접선에 수직인 평면으로 점을 사영하고, 그 평면 안의 주성분으로 너비 $w_k$와 두께 $t_k$(최대 범위)를 잰다. $W=2\max w$, $T=2\max t$이다.
- **역.** 중심 곡선을 $x=-0.8,-0.6,\dots,0.8$의 아홉 점 $S_0,\dots,S_8$에서 보간한다. 축의 길이는 역들의 꺾은선에, 양 끝 역에서 기부와 정단의 점까지를 끝 현 방향으로 사영한 길이를 더한 것이다. 40개 무게중심을 모두 잇는 꺾은선은 그 옆 방향 잡음까지 길이에 더해 무작위 구면 아래에서 최대 35 % 길게 잰다. 잡음 섞인 곡선의 길이는 위로 치우치기 때문이다 (`test_axis_length_is_not_inflated_by_the_random_sphere`).
- **굽음** $\hat\beta$. $A=S_0$, $B=S_4$, $C=S_8$로 두면 다음과 같다.

  $$\hat\beta=\frac{\angle(B-A,\ C-B)}{0.4}.$$

  축이 원호이면 $A$에서 $C$까지 접선이 $0.8\beta$ 돈다. 원주각 정리에 따라, $B$가 호 $AC$ 위 어디에 있든 $\angle ABC=\pi-0.4\beta$이므로 두 반현의 꺾임각은 정확히 $0.4\beta$이다. 그래서 가운데 역이 잡음으로 호를 따라 밀려도 원호의 굽음은 정확히 읽힌다 (`test_bend_is_read_by_the_inscribed_angle`). 점대칭인 S자 흔들림은 $B-A=C-B$가 되어 지워진다.
- **비평면성.** 가운데를 뺀 아홉 역의 특이값 $s_1\ge s_2\ge s_3$에서 $s_3/s_1$이다. 평면 곡선이면 0이다.
- **윤곽.** 너비를 세 칸 이동평균한 뒤 최댓값으로 나눈 $\bar w(x)$에서 다음을 읽는다.
  - 달걀: $(0.25,0.75)$의 평균에서 $(-0.75,-0.25)$의 평균을 뺀 값.
  - 머리: $\bar w(0.6)/\bar w(-0.6)$. 끝: $\tfrac12\big(\bar w(-0.8)+\bar w(0.8)\big)$.
  - 잘록함: $|x|<0.85$의 극소 가운데, 양쪽 최댓값 중 작은 것보다 8 % 넘게 낮은 것의 개수.

이름은 다음 순서로 처음 맞는 것을 붙인다.

| 순서 | 조건 | 이름 |
|---|---|---|
| 1 | 손가락 ≥ 2 / 혹 ≥ 5 (§5의 개수) | 손가락형 / 혹형 |
| 2 | 비평면성 > 0.065이고 $\hat\beta>0.75$ | 나선형 |
| 3 | 잘록함 ≥ 1 | 아코디언형 |
| 4 | $\hat\beta>0.75$ | 길이/너비 ≥ 2.4면 낫형, 아니면 콩팥형 |
| 5 | 길이/너비 ≥ 1.5이고 머리 > 1.6 또는 < 1/1.6 | 곤봉형 |
| 6 | 길이/너비 ≥ 1.9이고 끝 < 0.47 | 방추형 |
| 7 | $T/W<0.6$이고 길이/너비 < 1.6 | 납작형 |
| 8 | 길이/너비 < 0.97 / < 1.16 | 눌린형 / 둥근형 |
| 9 | < 1.6 | 달걀 > 0.08이면 거꿀달걀형, < −0.08이면 달걀형, 아니면 타원형 |
| 10 | < 2.0 | 끝 ≥ 0.6이면 장타원형, 아니면 타원형 |
| 11 | < 2.8 / 그 밖 | 긴 장타원형 / 길쭉형 |

- 굽음 문턱 0.75는 곧은 모양과 굽은 모양 사이에 있다. 반마다 16개, 모두 272개를 뽑아($v=0.3$) 무작위 구면과 미분동형사상까지 거치게 했더니, 곧은 14반은 $\hat\beta\le0.45$였고 낫형은 0.88, 콩팥형은 1.19, 나선형은 3.28 아래로 내려가지 않았다.
- 비평면성 문턱 0.065도 그렇다. 같은 표본에서 나선형이 아닌 16반은 0.025 이하, 나선형은 0.105 이상이었다.
- CIP 기술서는 모양을 그림으로 정하고 수치 경계를 주지 않는다. 위의 문턱은 이 모형에서 정한 것이다.

**다시 읽기의 정확도.** 손가락형과 혹형을 뺀 15반에서 반마다 16개를 퍼짐 $v=0.3$으로 뽑고, 무작위 구면과 미분동형사상까지 거친 곡면만 보고 이름을 붙였다 (`examples/atlas.py readback`; 혼동행렬은 `atlas.json`에 남는다). 240개 중 226개(94 %)가 뽑은 반의 이름으로 읽혔다.

- 특이형 7반은 112개가 모두 맞았다.
- 일반형 8반은 128개 중 114개(89 %)가 맞았다. 틀린 14개 중 13개는 길이/너비나 달걀 계수의 구간이 맞닿은 이웃 일반형으로 읽혔다. 타원형이 달걀형·거꿀달걀형으로 5개, 장타원형이 타원형으로 3개, 달걀형이 타원형·둥근형으로 3개, 둥근형이 눌린형으로 1개, 긴 장타원형이 장타원형으로 1개다. 남은 하나는 눌린형에서 잘록함을 하나 찾아 아코디언형으로 읽은 경우다.
- 무작위 구면에 $l=2$ 항이 있을 때는 같은 실험에서 207/240(86 %)이었다. 그때도 특이형은 모두 맞았고, 일반형이 95/128이었다. 둥근형(8/16)과 긴 장타원형(9/16)이 가장 많이 틀렸다. §1.4의 사중극이 길이/너비 비를 흔든 탓이다.

### 1.8 랜덤 생성과 모핑

§1.6의 법칙 μ는 감자를 하나씩 뽑는 규칙이다. 반도 품종도 사람이 고르지 않게 하려면 반을 뽑는 비율부터 정해야 한다. 그다음 두 감자 사이를 끊김 없이 지나가는 길을 정한다. 그 길 위의 모든 감자가 매장이어야 한다는 조건도 붙는다. 이 절이 그 셋을 적는다 (`tempered`, `PotatoParams.random`, `interpolate`, `great_circle`, `harvest.py`).

**온도.** 혼합 비율에 온도 $T>0$를 준다.

$$\pi^{(T)}_c=\frac{\pi_c^{1/T}}{\sum_{c'}\pi_{c'}^{1/T}},\qquad
\mu_T=\sum_c\pi^{(T)}_c\,\Pi_*\,\mathcal N_{\rm nat}(\theta_c,\Sigma).$$

$T=1$이면 $\mu_1=\mu$이다. $T\to\infty$이면 모든 반이 같은 비율로 나오고 (`math.inf`), 비율이 0인 반은 어느 온도에서도 빠진다.

**명제.** 반의 엔트로피 $H(\pi^{(T)})$는 $T$에 대해 증가한다. $\pi$가 균등분포가 아니면 순증가한다.

*증명.* $\beta=1/T$, $E_c=-\log\pi_c$로 두면 $\pi^{(T)}_c=e^{-\beta E_c}/Z(\beta)$인 깁스 분포다. $H=\beta\langle E\rangle+\log Z$이고, $\tfrac{d}{d\beta}\log Z=-\langle E\rangle$, $\tfrac{d}{d\beta}\langle E\rangle=-\operatorname{Var}E$이다. 따라서 $\tfrac{dH}{d\beta}=-\beta\operatorname{Var}_{\pi^{(T)}}(\log\pi)\le0$이고, 등호는 $\log\pi$가 지지집합에서 상수일 때뿐이다. $T$는 $\beta$의 감소함수다. $\square$

- 지금의 `MIXTURE`에서 $e^{H}$, 곧 실질적인 반의 수는 $T=1,2,4,\infty$에서 12.6, 15.7, 16.6, 17이다 (`test_entropy_of_the_class_grows_with_the_temperature`).

**전체 법칙에서 한 알.** `PotatoParams.random(seed, T)`는 씨앗 하나로 세 가지를 차례로 뽑는다.

1. 품종 껍질: 여섯 품종에서 균등하게.
2. 반: $c\sim\pi^{(T)}$.
3. 개체: $\theta\sim\Pi_*\mathcal N_{\rm nat}(\theta_c,\Sigma)$.

- 난수열은 `SeedSequence([seed, 0x7475])`로 따로 둔다. 같은 씨앗이 `generate`의 뒷단계도 정하므로, 감자 하나가 씨앗 하나로 다시 자란다 (`potato-launcher generate --random --seed …`).
- 껍질은 지정하더라도 언제나 한 번 뽑고 버린다. 그래서 껍질을 바꿔도 θ는 그대로다 (`test_random_potato_is_deterministic_in_its_seed`).
- $T=1$에서 600개를 뽑아 피어슨 검정을 해도 $\pi$가 기각되지 않는다 (`test_at_temperature_one_the_classes_follow_the_mixture`).

**모든 반을 보기까지.** 반 $c$가 확률 $p_c$로 독립하게 나올 때 모든 반이 한 번 이상 나오기까지의 개수 $N$은 쿠폰 수집가 문제다. 뽑기를 비율 1의 푸아송 과정으로 바꾸면 반마다 비율 $p_c$의 독립 과정이 된다. $\mathbb E N$은 모든 반이 도착하는 시각의 기댓값과 같으므로 다음이 성립한다 (Flajolet–Gardy–Thimonier 1992).

$$\mathbb E N=\int_0^\infty\Big(1-\prod_c\big(1-e^{-p_ct}\big)\Big)\,dt .$$

- 균등한 $m$반이면 $mH_m$이다. 페이지의 자동 모드가 쓰는 15반(손가락형과 혹형 제외)에서는 $15H_{15}=49.8$이다.
- 같은 15반을 $\pi$대로 뽑으면 138.4로 늘어난다. 가장 드문 나선형($p=1/96$)을 기다리는 시간이 대부분이다.
- 페이지는 이 적분을 간격 0.25의 중점 규칙으로 계산해 보여 준다.
- 17반 모두를 균등하게 40개 뽑을 때 모든 반이 나올 확률은 포함배제로 다음과 같다.

  $$\sum_{j=0}^{17}(-1)^j\binom{17}{j}\Big(1-\frac{j}{17}\Big)^{40}=0.165 .$$

  README의 수확 그림은 이 사건이 일어난 첫 씨앗(0)이다.

**두 감자 사이의 길: θ.** 자동 모드는 열쇠 θ₀, θ₁, …를 $\mu_T$에서 독립으로 뽑고, 이웃한 두 열쇠를 자연좌표의 선분으로 잇는다 (`interpolate`).

$$\theta(t):\quad L,\ W/L,\ T/W\ \text{는 로그선형},\quad p,\varepsilon,\zeta,\chi,\beta,\sigma,\omega,\Delta\tau\ \text{는 선형},\quad \psi_0(t)=\psi_0^a+t\,\big[\psi_0^b-\psi_0^a\big]_{(-\pi,\pi]} .$$

- 로그선형 성분은 §1.6에서 법칙이 가우스인 좌표다. 그래서 길이가 60에서 130 mm로 갈 때 중간값은 산술평균 95가 아니라 기하평균 88이다.
- 방위각은 원 위의 짧은 호를 따른다. $\psi_0=0.1$과 $2\pi-0.1$의 중점은 $\pi$가 아니라 0이다.
- 잘록함의 개수 $k$는 정수라서 선형으로 섞을 수 없다. 대신 깊이를 앞 절반에서 $\delta_a(1-2t)$로 0까지 내리고, 뒤 절반에서 $\delta_b(2t-1)$로 올린다.
  - $k$는 $t=\tfrac12$에서 바꾼다. 거기서 $\delta=0$이고, 윤곽의 잘록함 인자는 $\delta=0$이면 $k$와 무관하다.
  - 그래서 $t\mapsto X_{\theta(t)}$는 연속이다. 0.5 ± 10⁻⁷에서 두 곡면의 최대 차이는 10⁻⁵ mm 아래다 (`test_the_number_of_necks_switches_where_their_depth_is_zero`).
- 2차 성장(혹, 손가락)은 가까운 끝의 것을 쓴다. 페이지의 자동 모드는 이 두 반을 뽑지 않는다.

선분 위의 θ(t)는 $\mu_T$의 표본이 아니다. 두 반 사이를 지나는 중간 모양이고, 다시 읽으면 이웃 반의 이름이 붙을 수 있다.

**두 감자 사이의 길: G.** 무작위 구면은 두 열쇠의 단위분산 장 $g_a,g_b$를 대원(great circle)으로 잇는다 (`great_circle`).

$$g_t=\cos\!\big(\tfrac{\pi t}{2}\big)\,g_a+\sin\!\big(\tfrac{\pi t}{2}\big)\,g_b,\qquad G_t=\exp\!\big(\sigma_Gg_t-\tfrac{\sigma_G^2}{2}\big).$$

**명제.** $g_a,g_b$가 공분산 $C$인 독립 중심 가우스장이면, 모든 $t\in[0,1]$에서 $g_t$는 공분산 $C$인 중심 가우스장이다. 따라서 $G_t$는 길 위 어디서나 §1.4의 법칙을 따르고 $\mathbb E\,G_t=1$이다.

*증명.* 독립 가우스장의 선형결합은 가우스장이다. 그 공분산은 $\operatorname{Cov}(g_t(u),g_t(v))=\cos^2\!\tfrac{\pi t}{2}\,C(u,v)+\sin^2\!\tfrac{\pi t}{2}\,C(u,v)=C(u,v)$이다. $\square$

- 직선 $(1-t)g_a+tg_b$의 공분산은 $\big((1-t)^2+t^2\big)C$다. $t=\tfrac12$에서 분산이 절반이 되므로, 중간의 감자들이 눈에 띄게 매끈해진다.
- 대원의 $t=\tfrac12$는 직선 중점의 정확히 $\sqrt2$배다.
- 몬테카를로 검사: 300쌍에서 $t=0.3$의 분산이 $g_a$의 분산과 8 % 안에서 같고, 직선은 $(1-t)^2+t^2=0.58$배였다 (`test_great_circle_keeps_the_law_and_a_straight_line_does_not`).

**길 위의 모든 장면이 매장이다.** 인증 조건(§1.3)은 θ에 대해 볼록하다는 보장이 없다. 실제로 $\mu_\infty$에서 뽑은 400쌍의 선분을 $t=\tfrac14,\tfrac12,\tfrac34$에서 보면, 1200점 가운데 1점(눌린형→나선형, $t=\tfrac34$)이 허용집합 밖에 있었다. 그래서 장면마다 다음을 한다.

1. $G_t$를 곱한 곡면 자체를 인증한다.
2. 실패하면 §1.4처럼 축만 필요한 만큼 편다 (`embed_certified`, 페이지에서는 같은 이분법의 자바스크립트 이식).

곧은 축은 언제나 통과하므로 모든 장면은 인증된 매장이다 (`test_every_frame_between_two_random_potatoes_is_certified`).

- README의 변신 애니메이션: 열쇠 8개, 232장면 모두 인증되었고 펴야 했던 장면은 없었다.
- 페이지는 장면 계산을 생성기 함수로 잘게 나누어 한 틱에 7 ms씩만 쓴다. 다음 감자를 미리 계획하는 동안에도 화면이 멈추지 않는다.

**수확.** `harvest(n, seed, T)`는 $k$번째 감자의 씨앗을 `SeedSequence([seed, k])`로 만든다.

- 이 씨앗은 $n$과 무관하다. 그래서 $n$개짜리 수확은 더 큰 수확의 앞부분이고, 표의 어느 감자든 그 씨앗만으로 혼자 다시 자란다 (`test_harvest_seeds_are_a_stream`).
- `lay_out`은 놓인 자세(§8)의 감자를 평행이동만 해서 줄지어 놓는다.
  - 칸의 너비는 가장 긴 감자의 길이에 간격을 더한 것이다. 줄의 깊이는 그 줄에서 가장 넓은 감자의 너비에 간격을 더한 것이다.
  - 그래서 탁자 위의 경계상자들은 서로 겹치지 않고, 모든 감자가 $z=0$에 놓인 안정한 자세를 유지한다 (`test_lay_out_rests_every_tuber_on_the_table_without_overlap`).

---

## 2. 표면 기복과 SPDE

Whittle(1954)의 관찰과 Lindgren–Rue–Lindström(2011)의 방법을 쓴다. 2차원 다양체 위의 마테른 장은 다음 SPDE의 해다.

$$(\kappa^2-\Delta)^{\alpha/2}x=\mathcal W,\qquad \alpha=\nu+1,\qquad \rho=\sqrt{8\nu}/\kappa\ \text{(실용 범위)} .$$

$\mathcal W$는 백색잡음이다. 선형 유한요소와 집중 질량으로 이산화하면 $K=\kappa^2M+L$이 되고, 다음과 같이 표본을 뽑는다.

$$
\nu=1:\ x=K^{-1}M^{1/2}z,\qquad
\nu=3,5:\ x=(K^{-1}M)^{(\alpha/2)-1}K^{-1}M^{1/2}z,\qquad z\sim\mathcal N(0,I).
$$

공분산은 $\nu=1$에서 $K^{-1}MK^{-1}=Q^{-1}$, 정밀도는 $Q=KM^{-1}K$이다 (일반 $\alpha$도 같은 방식). 연산자가 **실제 감자 곡면** 위에 있으므로, 혹은 구면 매개화의 왜곡 없이 곡면 계량에서 등방이다.

| 장 | ν | 범위 ρ | 진폭 | 계산 레벨 |
|---|---|---|---|---|
| 혹(lumps) | 3 | 0.40 L | 1.0 % L | 5 |
| 물결(undulation) | 3 | 0.10 L | 0.25 % L | 6 |
| 미세 기복 | 3 | 0.02 L | 0.04 % L | 7 |

- 연산자는 모두 내재적 들로네 삼각분할(§0.1) 위에서 만든다. 그래야 $K$가 M-행렬이고, 정밀도 행렬이 계량만의 함수가 된다.
- 혹과 물결은 $h=L(a_1x_1+a_2x_2)$로 합쳐 아래의 포화를 거친 뒤 한 번에 법선 방향으로 올린다.
- 미세 기복은 껍질 단계(§6)에서 균열 부조와 함께 더한다.

**왜 ν = 3인가.** 2차원 마테른 장의 스펙트럼 밀도는 $S(k)\propto(\kappa^2+|k|^2)^{-(\nu+1)}$이다. 기울기 분산은 다음과 같다.

$$\mathbb E|\nabla x|^2\ \propto\ \int^{\Lambda}k^2S(k)\,k\,dk\ \sim\ \int^{\Lambda}k^{1-2\nu}\,dk .$$

- $\nu=1$이면 이 적분은 $\log\Lambda$로 발산한다. 마테른 장은 $\nu>m$일 때에만 $m$번 평균제곱 미분가능하다 (Stein 1999).
- 이산 장에서 차단 $\Lambda$는 메쉬 해상도다. 그래서 $\nu=1$ 장의 기울기 에너지는 메쉬 규모에 몰린다. 늘어난 삼각형에서는 그 성분이 긴 모서리를 따라 그려져 빗질 자국 같은 줄무늬가 된다.
- 법선 변위 $h$의 기울기는 곧 법선의 기울기이고, 2계 도함수는 곡률에 더해진다. $\nu=3$이면 둘 다 분산이 유한하다 ($k^{3-2\nu}$도 적분가능). 그래서 표본이 해상도에 둔감하다.

**법선 변위와 초점면.** 바깥 법선 $n$, 형태 연산자 $S=dn$ (볼록이면 주곡률 $\kappa_1\ge\kappa_2>0$)에 대해 $X'=X+hn$의 미분은 다음과 같다.

$$dX'=(I+hS)\,dX+n\otimes\nabla h .$$

주방향 $e_1,e_2$에서 $dX'(e_i)=(1+h\kappa_i)e_i+h_in$ ($h_i=\partial_{e_i}h$)이므로 새 법선은 다음과 같다.

$$n'\ \propto\ (1+h\kappa_1)(1+h\kappa_2)\,n-(1+h\kappa_2)h_1e_1-(1+h\kappa_1)h_2e_2 .$$

**명제.** 모든 점에서 $1+h\kappa_i>0$ ($i=1,2$)이면 $X'$는 몰입이고 $\langle n',n\rangle>0$이다. 곧 새 곡면은 국소적으로 옛 곡면 위의 법선 방향 그래프이고, 향이 보존된다. 이 조건이 처음 깨지는 곳은 평행곡면이 초점면(focal surface, 곡률중심의 자취)을 지나는 곳이다. $\square$

안쪽 변위($h<0$)는 큰 주곡률 $\kappa_1>0$에 막히고, 바깥 변위($h>0$)는 음의 주곡률($\kappa_2<0$, 안장 쪽 오목)에 막힌다. 그래서 변위를 다음처럼 **포화**시킨다 ($\theta=0.5$).

$$\tilde h=c\tanh(h/c),\qquad c=\begin{cases}\theta/\kappa_1 & h<0,\ \kappa_1>0,\\ \theta/(-\kappa_2) & h>0,\ \kappa_2<0,\\ \infty\ \ (\tilde h=h) & \text{그 밖.}\end{cases}$$

- $|\tilde h|<c$이므로 $1+\tilde h\kappa_i>1-\theta=0.5$이다. 명제의 조건이 구성상 성립한다 (`admissible_offset`).
- $\tilde h=h-h^3/3c^2+O(h^5)$라서 작은 기복은 거의 그대로다. $\tilde h$는 $h$에 대해 단조이고 $h=0$에서 $C^2$이다.
- 곡률은 레벨 6에서 루신키에비치 추정(§9)으로 구해 연장한다. 감자마다 $\min(1+\tilde h\kappa_i)$를 보고한다 (`relief_min_stretch`).
- fingerling seed 5는 기부 끝의 곡률반경이 변위와 같은 크기라서 포화가 최대 1.6 mm를 깎아 냈다. 포화가 없으면 이곳의 면이 뒤집혀 주름이 생긴다. 둥근 품종에서는 0.03–0.07 mm라 거의 작동하지 않는다.
- 전역 단사성, 곧 멀리 떨어진 두 부분이 만나지 않는다는 것에는 도달거리(reach; Federer 1959) 조건이 더 필요하다. 감자의 두께(30 mm 이상)가 변위(수 mm)보다 한 자릿수 커서 여기서는 문제가 되지 않지만, 감자마다 증명하지는 않는다.

> **참고.** 표본은 면적 가중 평균 0, $L^2(M)$ 분산 1로 **표본별 정규화**된다. 그래서 진폭 파라미터를 해석할 수 있지만, 엄밀히는 가우스 벡터가 아니라 그 방향(정규화된 가우스) 성분이다. 테스트는 정규화가 $10^{-9}$까지 맞는지, 그리고 ν가 커질수록 디리클레 에너지 $x^\top Lx$가 줄어드는지(더 매끈한지)를 확인한다.

---

## 3. 눈의 배치와 잎차례

감자는 땅속줄기(stolon) 끝이 비대한 **압축된 줄기**다. 눈은 그 마디의 겨드랑눈이고, 줄기의 생성 나선을 따라 놓인다.

$$
\phi_k=\phi_0+k\psi,\qquad \psi=360^\circ(1-\varphi^{-1})=137.50776^\circ,\qquad
t_k=t_0+(1-t_0)\Big(1-\big(1-\tfrac kN\big)^{\gamma}\Big).
$$

- $t\in[0,1]$은 기부(stolon 쪽, 0)에서 정단(rose end, 1)까지의 축 좌표다.
- $\gamma>1$이면 $dt_k/dk\propto(1-k/N)^{\gamma-1}$이므로 마디사이가 정단 쪽에서 짧아져 눈이 모인다. 실제 감자의 "rose end"가 이렇다.
- 정단눈은 $t=1$에 있다.

**아르키메데스 모자상자 정리.** 단위구면에서 높이 $x_1<x_2$ 사이 띠의 넓이는 $2\pi(x_2-x_1)$이다. 그래서 축 사상 $x=2t-1$은 **면적보존**이고, $t$는 정규화된 면적 좌표가 된다. 같은 $t$ 간격은 같은 넓이다 (Vogel 1979의 해바라기 모형과 같은 원리).

황금각은 연분수 $[0;2,1,1,1,\dots]$을 갖는 "가장 무리적인" 회전이다. 그래서 최선 근사분수가 피보나치 비가 되고, 사선 나선(parastichy)의 개수가 피보나치 수가 된다 (Douady–Couder 1996).

---

## 4. 눈 주변 지형과 측지 극좌표

### 4.1 이산 레비치비타 접속 (Knöppel et al. 2013; Sharp–Soliman–Crane 2019)

꼭짓점 $i$의 모서리각들을 $2\pi/\Theta_i$로 늘이면 1-고리가 유클리드 각도 차트가 된다.

- 반모서리 $i\to j$는 방향각 $\theta_{ij}\in[0,2\pi)$를 갖고, 접벡터는 복소수 $z=re^{i\phi}$로 쓴다.
- 평행이동은 $\rho_{ij}=\theta_{ji}+\pi-\theta_{ij}$, $z\mapsto e^{i\rho_{ij}}z$이다.

**명제 (이산 가우스–보네, 홀로노미).** 면 $f$의 홀로노미는 $K_f=\sum_{\partial f}\rho=\sum_{i\in f}\alpha_i^f\frac{2\pi-\Theta_i}{\Theta_i}$이다.

*증명.* 반시계 방향 면 $(i,j,k)$를 한 바퀴 돌면 $\sum\rho=3\pi+\sum_{v\in f}\tilde\alpha_v\equiv\sum_v\tilde\alpha_v-\pi\pmod{2\pi}$이다. 여기서 $\tilde\alpha_v=\alpha_v\cdot2\pi/\Theta_v$는 늘인 내각이다. $\sum_v\alpha_v=\pi$를 대입하면 위 식이 된다. 모든 면에서 합하면, 각 꼭짓점의 결손이 모서리각 비율대로 나뉘어 있다가 그대로 다시 모인다.

$$\sum_f K_f=\sum_i(2\pi-\Theta_i)=2\pi\chi\quad\text{(정확).}\qquad\square$$

### 4.2 벡터 열 방법과 로그 사상

$L^\nabla_{ij}=-\tfrac12(\cot\alpha+\cot\beta)\,e^{-i\rho_{ij}}$은 접속 라플라시안이다 (에르미트, PSD). 출발점 $p$에 대해 다음을 푼다.

$$(M+tL^\nabla)Y=\delta_p e^{i\theta_0},\qquad t=h^2 .$$

$Y/|Y|$는 최단 측지선을 따른 평행이동을 근사한다. 1-고리의 바깥 방향을 같은 식으로 퍼뜨리면 동경 방향 $R$을 얻는다. 측지 거리 $d$(열 방법, §4.3)와 묶으면 **로그 사상**(측지 극좌표)이 된다.

$$\log_p(x)=d(p,x)\,e^{i\theta(x)},\qquad \theta=\arg\big(R\,\overline H\big).$$

여기서 $H$는 기준 방향을 평행이동한 장이다.

- 눈마다 차트 $(\eta,\xi)=(\operatorname{Re},\operatorname{Im})\log_p$를 잡는다. 기준 방향은 축 좌표의 기울기 $\nabla t$, 곧 정단 쪽이다. 그러면 $\eta$는 정단 방향, $\xi=n\times\eta$이다.
- 단위구면 시험에서 각 오차의 중앙값은 $<1.5^\circ$, 거리의 평균 상대오차는 $<2\%$이다 (`test_log_map_on_sphere`).
- 감자에서는 이 계산을 눈마다 레벨 7의 국소 내재적 패치(§0.1) 위에서 한다. 바깥 연산자로 계산하면 fingerling의 두 눈에서 차트가 접혔다 (로그 사상의 야코비안이 음수인 면이 13 %, 20 %). 내재적 들로네 패치에서는 0 %다.

### 4.3 열 방법 측지 거리 (Crane–Weischedel–Wardetzky 2013)

$(M+tL)u=\delta_p$ (단, $t=h^2$), $X=-\nabla u/|\nabla u|$, 그리고 $L\varphi=-\nabla\!\cdot X$를 푼 뒤 $\varphi(p)=0$이 되도록 평행이동한다. 바라단(Varadhan) 공식의 이산판이다. 레벨 5 단위구면에서 평균 오차는 $\pi$의 1% 미만이다.

바라단 공식 $d(x,y)^2=\lim_{t\to0}-4t\log k_t(x,y)$이 말해 주듯 이 방법은 열이 양수라는 것을 전제한다. 음수 가중치가 만드는 음의 열은 이 전제를 깬다. 그래서 내재적 들로네 연산자(§0.1)에서 푼다. 늘어난 메쉬에서 평균 상대오차가 53 %에서 0.9 %로 준다 (`test_heat_method_on_a_bad_triangulation`).

### 4.4 눈의 부조

차트 좌표에서 정의하므로 부조는 내재적이다. 매개화나 바깥 모양과 무관하다. $r_e$는 눈 반지름, $e$는 신장률이고, $b_p(s)=(1-s^2)_+^p$로 둔다.

$$
\text{pit}=b_3\!\Big(\tfrac12\sqrt{(\xi/r_ee)^2+((\eta-0.12r_e)/r_e)^2}\Big),\qquad
\text{bud}=b_2\big(|\log_p|/0.38r_e\big),
$$
$$
\text{brow}=b_2\!\Big(\tfrac{\rho_e-1.3r_e}{0.5r_e}\Big)\cdot\cos^2\!\Big(\tfrac{\pi\vartheta}{2\cdot1.3}\Big)\mathbf 1_{|\vartheta|<1.3},\qquad
\rho_e=\sqrt{(\xi/e)^2+\eta^2},\ \vartheta=\operatorname{atan2}(\xi,-\eta).
$$

변위는 $-\text{depth}\cdot\text{pit}+\text{brow}\cdot b+0.3\,\text{depth}\cdot\text{bud}$이다.

- **눈썹**($\vartheta=0$)은 기부 쪽에 놓인다. 식물학적으로 눈썹은 겨드랑눈을 받치는 비늘잎의 흔적이다.
- 기부에는 땅속줄기 흔적(stolon scar)을 같은 방식으로 새긴다.

---

## 5. 혹과 손가락

혹과 손가락은 눈에서 일어나는 2차 성장이다. 둘 다 웬들랜드 커널 $\psi(r)=(1-r)_+^4(4r+1)$ (Wendland 1995, $C^2$)로 만든 콤팩트 지지 성장장의 흐름이다. 성장원 하나는 다음과 같다 (`growth_source`).

$$v(x)=\psi\!\big(\tfrac{|x-c|}{\sigma}\big)\Big(\beta n+\alpha\frac{x-c}{\sigma}\Big),\qquad c=x_{\text{eye}}-0.35\,r\,n,\quad \sigma=1.6\,r .$$

$n$은 눈의 바깥 방향, $r$은 성장원의 반지름이다. 밀기 $\beta=1.1h$와 팽창 $\alpha=0.9h$는 높이 $h$에 비례한다.

**성질.**

1. $v$는 립시츠이고 공 $B_\sigma(c)$ 밖에서 0이다. 공 밖의 점은 정지점이고, 궤적의 유일성 때문에 공 안의 점은 공을 떠나지 못한다. 그래서 공 안의 꼭짓점에만 흐름을 적용해도 **정확**하다.
2. 팽창 부분의 발산은
   $$\operatorname{div}\!\Big(\psi\tfrac{\alpha(x-c)}{\sigma}\Big)=\tfrac\alpha\sigma\big(3\psi+r\psi'\big)=\tfrac\alpha\sigma(1-r)^3(3+9r-32r^2)$$
   이다. 핵심부 $r<0.478$에서는 양수이고 바깥 껍질에서는 음수다. 콤팩트 지지 장은 반드시 $\int_{\mathbb R^3}\operatorname{div}v=0$이므로 이렇게 될 수밖에 없다.
3. 자라는 것은 **감자**다. 레이놀즈 수송정리에 따라 $\frac{d}{dt}|\Omega_t|=\int_{\Omega_t}\operatorname{div}v=\oint_{\partial\Omega_t}v\cdot n>0$이다. 핵심부가 껍질 안쪽에 있고 밀기 항이 바깥을 향하기 때문이다. 늘어난 부피는 `growth_volume_cm3`로 보고한다.
4. 흐름은 ℝ³의 미분동형사상이다(§1.5). 미분동형사상들의 합성도 미분동형사상이므로, 인증된 매장은 혹과 손가락이 붙은 뒤에도 매장이다.

**혹** (`knobbiness`). 정단 쪽일수록 혹이 잘 생긴다. 축 좌표 $t\in[0,1]$인 눈마다 확률 $\text{knobbiness}\cdot(0.3+0.7t^{1.5})$로 성장원 하나를 둔다. 반지름은 $r=\text{knob\_size}\cdot L\cdot U(0.7,1.3)$, 높이는 $r\cdot U(0.45,0.8)$이다.

**손가락** (`fingers`). 손가락은 끝에서 자라는 혹이다. 정단눈이 아니고 $0.3<t<0.95$인 눈 가운데, 서로 손가락 반지름의 3.2배보다 멀리 떨어진 눈을 고른다. 고른 눈마다 다음을 여섯 번 되풀이한다.

- 현재 끝 $x_{\text{tip}}$에 반지름 $r_j=r(1-0.25\,j/6)$, 높이 $\ell/6$인 성장원을 두고 시간 1만큼 흘린다. 끝의 꼭짓점도 함께 흘러가므로 다음 성장원은 새 끝에 놓인다.
- 방향 $d$는 처음에 바깥 법선에 정단 쪽 축 기울기 $\tfrac12\nabla t$를 더해 정규화한 것이다. 단계마다 $d\leftarrow(d+0.12\,\eta)/|\cdot|$, $\eta\sim\mathcal N(0,I_3)$로 조금씩 휜다.
- 길이는 $\ell=\text{finger\_length}\cdot L\cdot U(0.7,1.25)$, 반지름은 $r=\text{finger\_size}\cdot L\cdot U(0.85,1.15)$이다.

곡면에서 손가락과 혹을 가려 세는 것은 어렵다. 그래서 손가락형(손가락 ≥ 2)과 혹형(혹 ≥ 5)은 이 단계의 개수로 판정한다(§1.7). 정직하게 적으면, 이 두 이름만은 곡면이 아니라 생성 과정에서 읽는다 (`test_secondary_growth_fingers_and_knobs`).

---

## 6. 껍질

### 6.1 코르크 균열망 (russet)

러셋 껍질의 그물무늬는 주피(periderm)가 접선 방향 성장 변형을 견디지 못해 생기는 **균열**이다. 튜링 무늬가 아니다. 모형은 다음과 같다.

- **면적 변형률**: $J=\dfrac{m^{\text{potato}}_i/\sum m^{\text{potato}}}{m^{S^2}_i/\sum m^{S^2}}$. 매개 구면 대비 국소 면적 비다.
- **비균질 푸아송 과정**: 강도 $\lambda(x)=\sqrt{J(x)}/c^2$이고, $c$는 평균 균열 간격이다. 루이스–셰들러 솎아내기로 뽑는다. 최대 강도로 균질 과정을 뽑은 뒤 각 점을 확률 $\lambda/\lambda_{\max}$로 남긴다.
- **보로노이 균열 지시자**: $\chi=1-\operatorname{smoothstep}(0,w,d_2-d_1)$. $d_1\le d_2$는 가장 가까운 두 씨앗까지의 거리이고, 이등분면에서 $d_2-d_1=0$이다.
  - 거리는 ℝ³ 거리이므로 이것은 ℝ³ 보로노이 도형을 곡면에 제한한 것이다. 셀이 곡률반경보다 작으면 측지 보로노이 도형과 가깝다.
  - 좌표에는 마테른 장 세 개로 영역 왜곡($0.22c$)을 준다.
- **두 세대**: 굵은 망($2.2c$ 간격, 폭 $0.16c$)과 가는 망($c$ 간격, 폭 $0.10c$, 0.65배)을 겹쳐 오래된 균열과 새 균열을 흉내 낸다.

대안으로 `--russet-model turing`이 있다. 곡면 위 그레이–스콧 반응확산이다.

$$u_t=D_u\Delta u-uv^2+F(1-u),\qquad v_t=D_v\Delta v+uv^2-(F+k)v,\qquad F=0.039,\ k=0.058 .$$

명시적 오일러로 풀며, 안정 조건은 $\Delta t\le1.6/(D_u\lambda_{\max}(M^{-1}L))$이다. $\lambda_{\max}$는 거듭제곱법으로 구한다.

### 6.2 피목 (lenticels)

피목은 서로 억제하며 고르게 퍼진다. 그래서 유카셀의 가중 표본 제거(Yuksel 2015)로 만든 청색잡음 점집합을 쓴다.

- 가중치: $w_i=\sum_j(1-\min(d_{ij},2r_{\max})/2r_{\max})^{8}$.
- $r_{\max}=\sqrt{A/(2\sqrt3\,n)}$은 육각 채움 반지름이다.

### 6.3 색

모든 혼합은 선형 RGB에서 한다. 얼룩은 ν=3 마테른 장이고, 흙은 매끄럽게 한 평균곡률 $\tilde H<0$ (오목부)에 쌓인다. $\tilde H$는 음적 열 한 단계 $(M+tL)\tilde H=MH$, $t=(0.004L)^2$로 매끄럽게 한다. 무조건 안정이다. 명시적 방법은 $t\,\lambda_{\max}(M^{-1}L)$번의 부분 단계가 필요한데, 가는 감자 끝의 얇은 삼각형에서 $\lambda_{\max}$가 커져 단계 수가 폭증한다.

---

## 7. 구면으로 가는 등각사상

**균일화 정리.** $S^2$ 위의 모든 리만 계량은 둥근 계량과 등각동치다. 즉 미분동형사상 $f:M\to S^2$와 등각인자 $u$가 있어 $g_M=e^{2u}f^*g_{S^2}$이다. $f$는 뫼비우스 군 $PSL(2,\mathbb C)$의 작용을 빼고 유일하다.

1. **등각화 평균곡률흐름** (Kazhdan–Solomon–Ben-Chen 2012): $(M_t+\delta L_0)X_{t+1}=M_tX_t$. 처음의 강성 $L_0$는 고정하고 질량 $M_t$만 갱신한다. 매 단계 무게중심과 넓이 $4\pi$로 재정규화한다. 레벨 5에서 14단계 돌린 뒤 연장한다.
2. **뫼비우스 정규화**: 남은 3차원 자유도(쌍곡공간 $H^3$의 공 모형에서의 부스트)는 감자 넓이 측도의 밀어낸 측도의 중심이 원점이 되도록 고정한다 (Douady–Earle 1986의 등각 무게중심). 이때 쓰는 공 자기동형사상은 다음과 같고, 반복은 $a\leftarrow c/2$ ($c$는 현재 유클리드 무게중심)이다.
   $$T_a(x)=\frac{(1-|a|^2)(x-a)-|x-a|^2a}{1-2\langle a,x\rangle+|a|^2|x|^2}$$
3. **품질**: 면마다 아핀사상의 준등각 팽창률 $K=\sigma_1/\sigma_2\ge1$ ($K=1$이면 등각)과 뒤집힌 면의 수(0이면 이산 사상이 단사)를 잰다. russet(seed 7)은 평균 $K=1.14$로, 순진한 구면 매개화의 1.78보다 훨씬 작고, 뒤집힌 면은 0이다.

**등온좌표.** 북극을 정단눈의 상으로 둔 구면좌표 $(\theta,\phi)$에 메르카토르 좌표 $y=\ln\tan(\theta/2)$를 쓰면 다음이 성립한다.

$$ds^2_{S^2}=d\theta^2+\sin^2\theta\,d\phi^2=\sin^2\theta\,(dy^2+d\phi^2).$$

곧 $(\phi,y)$는 감자에서 두 점을 뺀 곳의 등온좌표다. 같은 간격의 체커보드는 감자 위에서 **정사각형**으로 보이고, 크기만 등각인자 $e^{u}$로 변한다. 수학 뷰 `conformal`과 갤러리의 "등각 격자" 모드가 이것이다. 텍스처 좌표는 같은 사상의 등장방형 $(u,v)=(\phi/2\pi+\tfrac12,\ \theta/\pi)$이며, 이음매와 극에서 꼭짓점을 쪼갠다.

---

## 8. 놓인 자세

다 자란 감자는 책상에 내려놓은 자세로 보여 준다. 강체가 평면 위에 놓이면 볼록껍질의 한 면으로 평면에 닿고, 위치에너지는 그 면 위에서 잰 질량중심의 높이다 (`resting_pose`).

**명제.** 질량중심 $c$에서 평면까지의 거리가 가장 작은 볼록껍질의 면 $f^*$에 눕히면, 위치에너지가 가장 낮고 안정한 평형이다.

*증명.* 볼록껍질 $P$는 면들이 정하는 반공간의 교집합이고 $c\in P$이다. $d=\min_f d\big(c,\operatorname{plane}(f)\big)$라 하자. 반지름 $d$인 공 $B(c,d)$는 모든 반공간에 들어가므로 $B(c,d)\subset P$이다. $c$에서 $\operatorname{plane}(f^*)$에 내린 수선의 발 $q$는 이 공의 경계에 있으므로 $q\in P\cap\operatorname{plane}(f^*)=f^*$이다. 곧 $c$를 바닥에 내린 점이 지지 다각형 $f^*$ 안에 떨어지므로 넘어지지 않는다. 위치에너지 $d(c,\operatorname{plane}(f))$는 $f^*$에서 가장 작다. $q$가 $f^*$의 경계에 떨어지는 경우만 중립 평형이고, 일반 위치에서는 일어나지 않는다. $\square$

- 질량중심은 균질한 입체로 보고, 원점과 각 면이 이루는 사면체의 부호 있는 부피로 잰다.
- $f^*$의 바깥 법선을 $-e_z$로 보내는 회전 뒤에, 기부→정단 현이 $+x$를 향하도록 수직축 둘레로 돌리고 $z\ge0$이 되게 올린다.
- 테스트는 질량중심을 바닥에 내린 점이 바닥에 닿는 면 안에 드는지 확인한다 (`test_resting_pose_is_stable`).

---

## 9. 감자마다 검증하는 정리

| 정리 | 이산 명제 | 상태 | `stats` 키 |
|---|---|---|---|
| 매장 (§1.3) | $\kappa r<1$, 쌍마다 공 검사나 국소 검사 | 256칸 인증서; 실패하면 축을 펴서 성립시킴 | `embedding_certified`, `embedding_max_kr` |
| 오일러 지표 | $V-E+F=2$ | 정확 | `euler_characteristic` |
| 가우스–보네 (데카르트) | $\sum_i(2\pi-\Theta_i)=2\pi\chi$ | 정확 (오차 ~$10^{-11}$) | `gauss_bonnet_error` |
| 이산 최대원리 | 내재적 들로네에서 $w_{ij}\ge0$ ⇒ $(M+tL)^{-1}\ge0$ | 검사 (뒤집기 수와 함께) | `delaunay_min_weight` |
| 몰입 (평행곡면) | $1+\tilde h\kappa_i\ge1-\theta>0$ | 구성상 보장, 검사 | `relief_min_stretch` |
| 홀로노미 | $\sum_fK_f=2\pi\chi$ | 정확 | `holonomy_total` |
| 푸앵카레–호프 (벡터장) | $\sum_f\operatorname{ind}_f=\chi$ | 정확, 정수 | `poincare_hopf_sum` |
| 푸앵카레–호프 (n-방향장) | $\operatorname{ind}_f\in\tfrac1n\mathbb Z$, 합 $\chi$ | 정확 | 뷰 `umbilics` |
| 반초프 임계점 정리 | $\sum_v(1-\tfrac{sc(v)}2)=\chi$ | 정확, 정수 | `banchoff_sum` |
| 윌모어 부등식 | $W/4\pi\ge1$ (구면에서만 등호) | 매끈한 정리; 이산 $W$는 근사 | `willmore_macro` |
| 단사성 | 등각사상에 뒤집힌 면 없음 | 검사 | `conformal_flipped_faces` |
| 안정 자세 (§8) | 질량중심의 수선의 발 $\in f^*$ | 증명 (§8), 테스트 | `test_resting_pose_is_stable` |
| 변신 경로 (§1.8) | 모든 장면의 $G_t$가 같은 법칙, 모든 장면이 인증된 매장 | 증명, 몬테카를로 테스트; 장면마다 인증 | `test_great_circle_keeps_the_law_and_a_straight_line_does_not`, `test_every_frame_between_two_random_potatoes_is_certified` |

**지수 공식.** 꼭짓점 장의 각 $\phi_i$에 대해 면 지수는 다음과 같다.

$$\operatorname{ind}_f=\frac1{2\pi n}\Big(\sum_{ij\in\partial f}\operatorname{wrap}\big(n\phi_j-n\phi_i-n\rho_{ij}\big)+nK_f\Big).$$

- 한 모서리를 공유하는 두 면에서 이 항들은 부호만 반대라 서로 지워진다 ($\rho_{ji}=-\rho_{ij}$).
- 그래서 합은 $\sum_fK_f/2\pi=\chi$가 된다. **어떤** 방향 배정에도 성립하는 조합적 항등식이다 (`test_poincare_hopf_any_n_direction_field`, n = 1…4).
- 생성 단계에서 쓰는 축 방향 기울기장은 정확히 두 개의 +1 특이점(기부와 정단)을 갖는다.

**배꼽점과 곡률선.** 주곡률 방향은 선장(line field, n = 2)이다.

- 계산: 루신키에비치(2004)의 면별 제2기본형식 최소제곱 적합.
- 평활화: $q=(\kappa_1-\kappa_2)e^{2i\theta}$를 n = 2 접속 라플라시안의 음적 열 한 단계 $(M+tL^\nabla_2)z=Mq$로 매끄럽게 한다 (Knöppel et al. 2013).
- 특이점이 배꼽점이고, 지수는 $\pm\tfrac12$이며 합은 2다.
- 삼축 타원체 $a>b>c$는 정확히 네 개의 $+\tfrac12$ 배꼽점을 $\big(\pm a\sqrt{\tfrac{a^2-b^2}{a^2-c^2}},\,0,\,\pm c\sqrt{\tfrac{b^2-c^2}{a^2-c^2}}\big)$에 갖는다 (고전). 레벨 5 메쉬에서 평활화 없이도 네 점 모두 $+\tfrac12$로 검출되고, 닫힌 꼴 위치와의 거리는 $a$의 0.3% 이내다 (`test_umbilics_of_triaxial_ellipsoid`).
- 감자 몸통에서는 여기에 $(+\tfrac12,-\tfrac12)$ 쌍이 더해진다. russet seed 7은 $7\cdot\tfrac12-3\cdot\tfrac12=2$이다.
- 카라테오도리 추측(매끈한 볼록 구면의 배꼽점은 적어도 2개)의 맥락에 있는 그림이다.

**반초프 정리.** 일반 위치의 함수(인접 꼭짓점의 값이 서로 다름; 같으면 꼭짓점 번호로 순서를 정함)에 대해 1-고리 위 $f-f(v)$의 부호 변화 수가 $sc(v)$이다.

- 극대·극소의 지수는 +1, 안장점은 −1, 원숭이안장점은 −2이다.
- russet seed 7의 혹 장은 극값 19 − 안장점 17 = 2 이다.

---

## 10. 필러로 깎기

`peel.py`. 감자를 정단 눈부터 너비 $w$, 두께 $h$인 띠 하나로 깎는다고 보고, 버리는 살의 부피, 띠의 길이와 펼친 모양, 띠가 몇 줄 필요한지를 계산한다. 명령은 `potato-launcher peel`이다.

### 10.1 버리는 살 (슈타이너 공식, Steiner 1840)

두께 $h$로 깎으면 겉면에서 안쪽으로 $h$만큼 들어간 평행곡면까지가 떨어져 나간다. 깊이 $t$의 평행곡면에서 넓이 요소는

$$dA_t=(1-t\kappa_1)(1-t\kappa_2)\,dA=(1-2tH+t^2K)\,dA$$

이고, 이것을 $0\le t\le h$에서 적분하면 다음을 얻는다.

$$V(h)=A\,h-M\,h^2+\frac{h^3}{3}\int K\,dA,\qquad M=\int H\,dA.$$

구면과 위상이 같은 곡면에서는 가우스–보네 정리로 $\int K\,dA=4\pi$이므로, 마지막 항은 모양과 상관없이 $\tfrac{4\pi}3h^3$이다.

- 이산판: $M$은 모서리마다 $\tfrac12\ell_e\theta_e$를 더한 값이다. $\theta_e$는 부호 있는 이면각으로, 볼록한 모서리에서 양수다. $\int K\,dA$는 각 결손의 합이라 정확히 $2\pi\chi=4\pi$이다. 다면체에 대한 슈타이너 공식과 같은 꼴이다.
- 성립 범위: 평행곡면이 접히지 않아야 하므로 $h<1/\kappa_{\max}$에서 맞다 (도달 거리, Federer 1959). 코드는 $\kappa_1$의 99.9 백분위수로 이 값을 잰다 (`Peel.reach`).
- 검증: 반지름 $R$인 구에서 $\tfrac{4\pi}3\big(R^3-(R-h)^3\big)$와 같다. 울퉁불퉁한 구와 감자에서는 꼭짓점을 법선 방향으로 직접 옮겨 잰 부피와 1 % 안에서 맞는다 (`test_steiner_is_exact_on_a_ball`, `test_steiner_matches_the_inner_parallel_surface`, `test_peel_a_potato`).
- 얇게 깎으면 $V\approx A\,h$이다. 등주 부등식 $A^3\ge36\pi V^2$ 때문에 부피가 같으면 공이 가장 적게 버린다. russet seed 7을 1 mm 두께로 깎으면 240.5 cm³ 중 20.2 cm³(8.4 %)를 버리고, 같은 부피의 공보다 11 % 더 버린다.

### 10.2 한 줄로 깎는 길

정단 눈에서 잰 측지 거리를 $d$라 하자 (§4.3). 여기에 정단과 반대쪽 끝($d$가 가장 큰 점)을 한 번씩 감아 도는 각 $\psi$를 쓴다. $\psi$는 매개 구면을 정단에서 입체사영하고, 반대쪽 끝의 상을 원점으로 옮긴 평면에서 잰 편각이다 (`pole_angle`). 이렇게 잡은 $\psi$는 두 끝점 말고는 어디서도 감기지 않는다.

필러 날의 가운데가 지나는 길은 다음 곡선이다.

$$\frac{d}{w}-\frac{\psi}{2\pi}\in\mathbb Z$$

- $\psi$가 $2\pi$ 늘 때마다 $d$가 $w$ 늘므로, 이 곡선은 정단에서 반대쪽 끝까지 이어지는 나선 하나다.
- 같은 $\psi$에서 이웃한 두 바퀴는 $d$가 정확히 $w$ 차이 난다. $|\nabla d|=1$이므로 바퀴 사이의 측지 거리도 $w$이고, 띠 너비는 어디서나 $w$에 가깝다.
- 띠가 겉면을 한 번 덮으므로 길이는 $L\approx A/w$이다.
- 추출: 면마다 $\psi$를 펼친다(두 끝점에 닿은 면은 건너뛴다). 모서리에서 정수 준위를 지나는 점을 구하고, 같은 면에서 같은 준위의 두 점을 잇고, 이은 선분을 사슬로 엮는다 (`spiral_centerlines`).
- 검증: 구에서 $L\,w/A=1\pm0.01$이고, 바퀴 사이 현 길이의 중앙값이 $2R\sin(w/2R)$이다 (`test_spiral_on_a_ball_is_one_strip_of_constant_width`). russet seed 7을 $w=15$ mm로 깎으면 띠는 1.38 m($A/w$ = 1.39 m), 9.5바퀴이고, 바퀴 사이 너비의 5–95 % 구간은 0.96–1.02 $w$이다.

### 10.3 펼친 껍질의 모양

폭이 좁은 띠는 바닥에 펴도 늘어나지 않는다고 보면, 편 띠의 가운데 선의 곡률은 감자 위에서 잰 측지곡률 $\kappa_g$와 같다. 법곡률 쪽은 띠가 펴지면서 없어진다. 그래서 펼친 모양은 곡률이 $\kappa_g(s)$인 평면곡선이고, 접선각 $\int\kappa_g\,ds$를 적분해서 그린다 (`develop`).

$k$번째 바퀴가 감싸는, 이미 깎인 부분을 $D_k$라 하면 가우스–보네 정리로

$$\oint_{\partial D_k}\kappa_g\,ds=2\pi-\int_{D_k}K\,dA$$

이다. 펼친 껍질이 한 바퀴 동안 도는 각이 바로 이 값이다.

- 처음에는 $D_k$가 작아서 거의 $2\pi$를 돌고, 껍질이 돌돌 말린다.
- $D_k$에 곡률이 $2\pi$(전체 $4\pi$의 절반) 모이는 허리에서 도는 각이 0이 되어 곧게 펴진다.
- 그 뒤로는 음수가 되어 반대쪽으로 말린다. 그래서 한 줄로 깎은 껍질은 S자가 된다.
- 반지름 $R$인 구에서 $k$번째 바퀴는 $2\pi\cos\big(w(k+\tfrac12)/R\big)$만큼 돈다 (`test_flat_strip_turns_as_gauss_bonnet_says`). russet seed 7은 바퀴마다 +0.80, +0.31, −0.03, … (단위 $2\pi$)를 돌고, 가우스–보네로 미리 계산한 값은 +0.81, +0.30, −0.03, …이다.
- $\kappa_g$는 가운데 선을 같은 간격으로 다시 뽑아 가우스 평활화($\sigma=w/5$)한 뒤, 곡률 벡터를 $N\times T$에 내려서 구한다.

### 10.4 띠가 몇 줄 필요한가

띠는 $d$의 등위선을 따라 내려가므로, $d$의 극댓값마다 나선 하나가 끝난다. 손가락 끝이나 큰 혹처럼 극댓값이 하나 더 있으면 띠도 한 줄 더 필요하다.

- 구면에서 모스 이론(Milnor 1963)으로 (극대 수) − (안장점 수) + (극소 수) = 2이다. 극소는 정단 하나이므로 극대는 안장점보다 하나 많다.
- 폭이 $w$보다 작은 혹은 한 바퀴 안에 깎여 나간다. 그래서 0차원 지속성(상위 등위집합을 합집합-찾기로 추적)이 $w$ 이상인 극대만 센다 (`persistent_maxima`, Edelsbrunner–Letscher–Zomorodian 2002).
- 검증: 높이 1.0과 0.6인 혹 두 개를 올린 구에서 극대 2개와 두 번째 지속성 0.593을 찾고, 문턱을 0.7로 올리면 1개만 남는다 (`test_persistent_maxima_count_strips`).

### 10.5 남는 눈

눈 구덩이가 $h$보다 깊으면 필러 날이 바닥에 닿지 않아 눈이 남는다 (`Eye.depth > h`). russet seed 7을 1 mm로 깎으면 눈 15개 중 1개가 남는다.

### 10.6 웹 데모

웹 페이지는 같은 계산을 레벨 5 메쉬(꼭짓점 10,242개)에서 자바스크립트로 한다.

- 행렬을 야코비 전처리 켤레기울기법으로 풀기 때문에 열 방법의 시간을 $t=16h^2$로 키운다. $u$가 $e^{-d/\sqrt t}$ 꼴로 줄어서, $t=h^2$이면 먼 쪽 값이 반올림 오차에 묻히기 때문이다.
- 기본 감자 $\theta_0$에서 띠 길이와 $A/w$의 차이는 1 % 안이고, 바퀴마다 도는 각은 가우스–보네 값과 0.01바퀴 안에서 맞는다.

---

## 11. 렌더링

numpy만으로 만든 소프트웨어 래스터라이저다.

- z-버퍼와 크기별 삼각형 묶음으로 래스터화한다.
- 키라이트 그림자는 PCF 그림자맵이다.
- 차폐(AO)는 피보나치 방향의 깊이맵에서 구한다.
- 바닥 AO는 평면이 평평하다는 점을 이용한다. 꼭짓점 군집화로 단순화한 차폐물(Rossignac–Borrel 1993)에 대해 세계 좌표 격자에서 72방향 코사인 가중 가시성을 구하고 흐린다.
- 뷰의 측지선과 유선은 이중반사법의 회전최소화틀(RMF; Wang–Jüttler–Zheng–Liu 2008)로 쓴 가는 관으로 그린다. RMF는 접선 둘레의 각속도가 0이라 관이 꼬이지 않는다 (`test_rotation_minimizing_frames`).
- 수학 오버레이는 픽셀마다 무게중심 보간한 스칼라장 $f$로 그린다. 등고선까지의 화면 거리는 $|\operatorname{frac}(f/\Delta+\tfrac12)-\tfrac12|\,\Delta/|\nabla_{\text{screen}}f|$이다. $|\nabla_{\text{screen}}f|$는 한쪽 차분 중 작은 값이라 실루엣에서 번지지 않는다 (셰이더 `fwidth`의 소프트웨어판).

---

## 12. 한계

- 기복 단계는 포화된 오프셋으로 국소 몰입이 보장된다 (§2). 다만 곡률은 레벨 6 추정치이므로, 이 보장은 추정 곡률에 대한 것이다.
- 눈, 균열, 미세 기복의 변위는 여전히 진폭이 곡률반경보다 훨씬 작다는 데 기댄다. fingerling seed 5에서는 눈 구덩이 안의 작은 면 36개가 뒤집힌다. 등각사상의 뒤집힌 면 검사가 결과 메쉬 향의 일관성을 간접적으로 확인한다.
- **늘어난 삼각형의 해상도.** 길쭉한 품종에서는 구면 매개화가 축 방향으로 약 3배 늘어난다. 내재적 들로네는 연산자를 고치지만 꼭짓점을 더하지는 않는다.
  - 그래서 짧은 방향 너비가 긴 모서리 세 개 남짓보다 좁은 특징은 덜 해상된다. fingerling의 눈 11개 중 2개에 희미한 줄무늬가 남는 이유다.
  - 고치는 길은 비등방성을 줄이는 재매개화 $\psi:S^2\to S^2$이다. 장축 반지름 $a$, 단축 반지름 $b$인 회전타원체의 경선 방향 계량은 $m(\Theta)=\sqrt{a^2\sin^2\Theta+b^2\cos^2\Theta}$이다.
  - 위도를 $\int\sqrt{m(\Theta)/b}\,d\Theta/\sin\Theta=\log\tan(\theta'/2)$로 바꾸면 비등방성이 $m/b$에서 $\sqrt{m/b}$로 준다 (3에서 1.7로). 완전 등각인 $\int m/(b\sin\Theta)\,d\Theta$와 달리 지수적인 넓이 왜곡도 피한다.
  - 아직 구현하지 않았다.
- 열 방법 거리와 벡터 열 방법의 각도는 근사다 (위 수치).
- 필러 계산(§10)은 띠가 늘거나 줄지 않는다고 본다. 실제 껍질은 두께가 있어 조금 늘고 줄며, 곡률이 큰 곳에서는 찢어진다.
- 나선형이나 낫형처럼 비틀린 감자에서는 $d$의 등위선 간격이 고르지 않아 바퀴 사이 너비가 퍼진다. russet 껍질에 spiral 모양, seed 7이면 5–95 % 구간이 0.78–1.35 $w$이다.
- 반초프 지수는 레벨 5 PL 함수의 정리다. 매끈한 장의 임계점과의 대응은 해상도에 따라 상쇄 쌍이 생기거나 사라질 수 있다. 합은 언제나 2다.
- 매장 인증서는 곡면의 표본점(메쉬 꼭짓점)으로 잰 $r$에 대한 것이다. 꼭짓점 사이의 삼각형은 $r$을 (모서리 길이)²×곡률 정도만큼 넘을 수 있고, 인증서는 이것을 따로 부풀리지 않는다.
- 모양의 이름(§1.7)을 붙이는 문턱은 이 모형에서 정한 것이다. CIP 기술서는 모양을 그림으로 정의한다. 손가락형과 혹형은 곡면이 아니라 2차 성장의 개수로 판정한다.
- 일반형 여덟 가지는 길이/너비 비의 구간으로 갈리는데, 무작위 미분동형사상만으로도 이 비가 개체마다 ±5 % 흔들린다. 그래서 이웃한 일반형끼리는 다시 읽기가 틀릴 수 있다 (§1.7의 수치).
- 품종 프리셋, 모양의 반 평균 $\theta_c$, 혼합 비율 $\pi_c$는 재배품종과 CIP 그림의 **인상**을 흉내 낸 것이지 측정값이 아니다.

---

## 참고문헌

- Banchoff, T. (1967). Critical points and curvature for embedded polyhedra. *J. Differential Geometry* 1, 245–256.
- Barr, A. H. (1981). Superquadrics and angle-preserving transformations. *IEEE CG&A* 1(1), 11–23.
- Beg, M. F., Miller, M. I., Trouvé, A., Younes, L. (2005). Computing large deformation metric mappings via geodesic flows of diffeomorphisms. *IJCV* 61(2), 139–157.
- Bishop, R. L. (1975). There is more than one way to frame a curve. *Amer. Math. Monthly* 82(3), 246–251.
- Bobenko, A. I., Springborn, B. A. (2007). A discrete Laplace–Beltrami operator for simplicial surfaces. *Discrete Comput. Geom.* 38(4), 740–756.
- do Carmo, M. P. (1976). *Differential Geometry of Curves and Surfaces*. Prentice-Hall.
- Crane, K., Weischedel, C., Wardetzky, M. (2013). Geodesics in heat. *ACM TOG* 32(5), 152.
- Douady, A., Earle, C. J. (1986). Conformally natural extension of homeomorphisms of the circle. *Acta Math.* 157, 23–48.
- Douady, S., Couder, Y. (1996). Phyllotaxis as a dynamical self organizing process, Part I. *J. Theor. Biol.* 178, 255–274.
- Edelsbrunner, H., Letscher, D., Zomorodian, A. (2002). Topological persistence and simplification. *Discrete Comput. Geom.* 28(4), 511–533.
- Federer, H. (1959). Curvature measures. *Trans. Amer. Math. Soc.* 93, 418–491.
- Fisher, M., Springborn, B., Schröder, P., Bobenko, A. I. (2007). An algorithm for the construction of intrinsic Delaunay triangulations with applications to digital geometry processing. *Computing* 81(2–3), 199–213.
- Flajolet, P., Gardy, D., Thimonier, L. (1992). Birthday paradox, coupon collectors, caching algorithms and self-organizing search. *Discrete Applied Mathematics* 39(3), 207–229.
- Gómez, R. (2006). *Guía para las caracterizaciones morfológicas básicas en colecciones de germoplasma de papa*. Centro Internacional de la Papa (CIP), Lima.
- Gonzalez, O., Maddocks, J. H. (1999). Global curvature, thickness, and the ideal shapes of knots. *PNAS* 96(9), 4769–4773.
- Indermitte, C., Liebling, Th. M., Troyanov, M., Clémençon, H. (2001). Voronoi diagrams on piecewise flat surfaces and an application to biological growth. *Theoret. Comput. Sci.* 263, 263–274.
- Iserles, A., Munthe-Kaas, H. Z., Nørsett, S. P., Zanna, A. (2000). Lie-group methods. *Acta Numerica* 9, 215–365.
- Jobard, B., Lefer, W. (1997). Creating evenly-spaced streamlines of arbitrary density. *Visualization in Scientific Computing ’97*, 43–55.
- Kahan, W. (2014). Miscalculating area and angles of a needle-like triangle. Lecture notes, University of California, Berkeley.
- Kazhdan, M., Solomon, J., Ben-Chen, M. (2012). Can mean-curvature flow be modified to be non-singular? *Computer Graphics Forum* 31(5), 1745–1754.
- Knöppel, F., Crane, K., Pinkall, U., Schröder, P. (2013). Globally optimal direction fields. *ACM TOG* 32(4), 59.
- Lewis, P. A. W., Shedler, G. S. (1979). Simulation of nonhomogeneous Poisson processes by thinning. *Naval Res. Logistics Quarterly* 26(3), 403–413.
- Lindgren, F., Rue, H., Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: the SPDE approach. *J. R. Stat. Soc. B* 73(4), 423–498.
- Litherland, R. A., Simon, J., Durumeric, O., Rawdon, E. (1999). Thickness of knots. *Topology Appl.* 91(3), 233–244.
- Meyer, M., Desbrun, M., Schröder, P., Barr, A. H. (2003). Discrete differential-geometry operators for triangulated 2-manifolds. *Visualization and Mathematics III*, 35–57.
- Milnor, J. (1963). *Morse Theory*. Princeton University Press.
- Moreland, K. (2009). Diverging color maps for scientific visualization. *ISVC 2009*.
- Muinonen, K., Nousiainen, T., Fast, P., Lumme, K., Peltoniemi, J. I. (1996). Light scattering by Gaussian random particles. *JQSRT* 55(5), 577–601.
- Pearson, J. E. (1993). Complex patterns in a simple system. *Science* 261, 189–192.
- Pinkall, U., Polthier, K. (1993). Computing discrete minimal surfaces and their conjugates. *Experimental Mathematics* 2(1), 15–36.
- Rossignac, J., Borrel, P. (1993). Multi-resolution 3D approximations for rendering complex scenes. *Modeling in Computer Graphics*, 455–465.
- Rusinkiewicz, S. (2004). Estimating curvatures and their derivatives on triangle meshes. *3DPVT 2004*.
- Sharp, N., Soliman, Y., Crane, K. (2019). Navigating intrinsic triangulations. *ACM TOG* 38(4), 55.
- Sharp, N., Soliman, Y., Crane, K. (2019). The Vector Heat Method. *ACM TOG* 38(3), 24.
- Stein, M. L. (1999). *Interpolation of Spatial Data: Some Theory for Kriging*. Springer.
- Steiner, J. (1840). Über parallele Flächen. *Monatsbericht der Königlich Preussischen Akademie der Wissenschaften zu Berlin*, 114–118.
- Turing, A. M. (1952). The chemical basis of morphogenesis. *Phil. Trans. R. Soc. B* 237, 37–72.
- Van Oosterom, A., Strackee, J. (1983). The solid angle of a plane triangle. *IEEE Trans. Biomed. Eng.* 30(2), 125–126.
- Vogel, H. (1979). A better way to construct the sunflower head. *Math. Biosciences* 44, 179–189.
- Wang, W., Jüttler, B., Zheng, D., Liu, Y. (2008). Computation of rotation minimizing frames. *ACM TOG* 27(1), 2.
- Wendland, H. (1995). Piecewise polynomial, positive definite and compactly supported radial functions of minimal degree. *Adv. Comput. Math.* 4, 389–396.
- Whittle, P. (1954). On stationary processes in the plane. *Biometrika* 41, 434–449.
- Willmore, T. J. (1965). Note on embedded surfaces. *An. Şti. Univ. “Al. I. Cuza” Iaşi* 11B, 493–496.
- Yuksel, C. (2015). Sample elimination for generating Poisson disk sample sets. *Computer Graphics Forum* 34(2), 25–32.
