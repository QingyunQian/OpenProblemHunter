# Reflection at a confining bag wall can select a finite speed below a second balance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

### Setup

Use natural units. The deconfined phase has false-vacuum energy $B=gT_*^4/\pi^2$ and $g=100$ light scalar quasiparticle channels with classical Maxwell–Boltzmann populations. The confined phase has zero vacuum energy and a gap $m=20T_*$ in all these channels. A transmitted excitation is a heavy neutral effective mode. This is the bag approximation to confinement with a mass barrier. $T_*$ is the bag pressure scale, approximately the coexistence temperature if the heavy gas is thermally populated in equilibrium. Take $T_*=100$ GeV and surface energy $\sigma=10^3 B/T_*$. The numerical answers scale with $T_*$ and $\sigma/B$.

The plasma temperature before nucleation is prescribed as $T/T_*=0.08,0.095,0.11$. There is no incoming flux from the cold bubble. Use an unperturbed upstream bath: reflected particles are lost from the incident ensemble and their energy and momentum are carried off without a returning shock. Ignore expansion of the universe over the growth time, other friction channels and reheating. Assume an abrupt interface for quasiparticle scattering with macroscopic curvature radius much larger than microscopic wavelengths. The step is an idealization, the tension an independent surface parameter. Take a vacuum-like seed at rest at $R=3\sigma/B$. Use equal simultaneous bubbles with center separation $2R_{\rm col}$, where $B R_{\rm col}/\sigma=10^3$ or $10^5$. These are inputs to a growth problem, without computing a nucleation rate.

### Force for the whole velocity interval

Let $p>0$ be the magnitude of the incident normal momentum in the wall frame, $E$ the wall-frame energy, $v$ the wall speed, $\gamma=(1-v^2)^{-1/2}$ and $d=\gamma(1+v)$. Above threshold set $q=\sqrt{p^2-m^2}$. Matching a scalar wave and its normal derivative gives reflected flux fraction $(p-q)^2/(p+q)^2$. The remaining flux is transmitted. The mean normal impulse per incident particle is
$$
\Delta p=\begin{cases}2p,&p\le m,\\
2p(p-q)/(p+q),&p>m .
\end{cases}
$$
Indeed the two impulses above threshold are $2p$ and $p-q$. The opposing pressure is the incident number flux times this impulse. Integrating transverse momenta with $p_\perp dp_\perp=E\,dE$ gives
$$
P=g\int_{p>0}\frac{d^3p}{(2\pi)^3}\frac pE e^{-\gamma(E-vp)/T}\Delta p
=\frac{gT}{4\pi^2\gamma}\int_0^\infty p\Delta p\,e^{-p/(dT)}dp .
$$
This includes the equilibrium-side incident pressure. The net planar force is $B-P$, with no second subtraction of a thermal free energy. At rest and large gap the reflected pressure tends to $gT^4/\pi^2$.

Write $z=m/(dT)$, $\alpha=(T/m)^2$ and
$$
h(y)=\begin{cases}
4y^2,&0\le y\le1,\\
4y^2/(y+\sqrt{y^2-1})^2,&y>1.
\end{cases}
$$
Then
$$
\frac{P}{B}=A\frac{F(z)}{1+\alpha z^2},\qquad
A=\frac{m^2T^2}{4T_*^4},\quad
F(z)=z\int_0^\infty e^{-zy}h(y)\,dy .
$$
The bounded kernel goes from 0 to 4 and then down to 1. Dominated convergence in $u=zy$ gives $P(\infty)/B=A$. Over a finite boost range the plasma resolves the enhanced impulse near threshold. The limit alone does not decide the trajectory.

### Counting the balances

Set $c=1/A$. The sign of $P-B$ equals that of
$$
L(z)=\int_0^\infty e^{-zy}(h(y)-c)\,dy-c\alpha z .
$$
For $1<c<4$, let $u<w$ be the two zeros of $h-c$. For $D=d/dz$,
$$
(D+w)(D+u)L=
\int e^{-zy}(w-y)(u-y)(h(y)-c)\,dy
-c\alpha (w+u+uwz)<0 .
$$
Both terms have the indicated sign. Two applications of Rolle's theorem with positive integrating factors imply at most two zeros. For $0<c\le1$ one sign change gives $(D+u)L<0$, so there is at most one. For $c\ge4$ the drag stays below $B$. Only $0<z\le m/T$ is physical.

At $T/T_*=0.095$, $A=0.9025$. The independently evaluated $P/B$ at $\gamma=50,150,300,2000$ is about $0.750,1.087,1.076,0.947$. Thus there are exactly two balances, $\gamma_1\simeq89.26$ and $\gamma_2\simeq776.67$. The second has the unstable sign in the planar problem. At 0.11 the values at 25 and 100 are 0.573 and 1.419, giving exactly one root near 42.83.

At 0.08 use the envelope in [envelope.py](../envelope.py). For $z<0.03$, split at $y=2$ to bound $F$ by $8z+h(2)$. For $z\ge4$, $F\le8/z^2$. In between, replace $h$ by the maximum of the two endpoint values on each interval, splitting at 1 and bounding the tail from 6 by $h(6)$. Integrate each step exactly and use $F(z')\le(z'/z)F(z)$ for $z'\ge z$ on a ratio-1.005 mesh. The middle upper estimate is below 1.23 and the combined upper estimate below 1.40, leaving ample margin to $1/A=1.5625$. These are floating-point evaluations with margin, without interval rounding.

### Expansion and collision

The shell energy equation is $d(4\pi R^2\sigma\gamma)/dR=4\pi R^2(B-P)$. Put $r=BR/\sigma$. The speed at any radius follows from
$$
\gamma'=1-P(\gamma)/B-2\gamma/r,\quad \gamma(3)=1,\qquad
v=\sqrt{1-\gamma^{-2}} .
$$
The initial outward derivative is positive. At any later zero of $\gamma'$ the second derivative is $2\gamma/r^2>0$, precluding a first turn from positive to negative. A finite first pressure balance is an upper barrier since the derivative there would be negative. The only possible limiting value below or at that barrier is the first balance itself. If there is no balance and $A<1$ the solution is unbounded, and integrating $(r^2\gamma)'$ gives $\gamma/r\to(1-A)/3$. Thus even when the *asymptotic* drag would permit continuing acceleration, an earlier balance can stop it.

Take terminal to mean within 1% of the limiting Lorentz factor. Exact balance is attained only asymptotically. The last column is $d\log\gamma/d\log r$, useful when speeds round nearly to unity.

| $T/T_*$ | $r_{\rm col}$ | $\gamma$ | $v$ | $P/B$ | slope |
|---:|---:|---:|---:|---:|---:|
|0.080|1,000|110.12|0.9999588|0.71667|0.573|
|0.080|100,000|11646|0.999999996|0.64709|1.030|
|0.095|1,000|61.98|0.9998698|0.86125|0.239|
|0.095|100,000|88.71|0.9999365|0.99822|0.0061|
|0.110|1,000|38.56|0.9996636|0.91915|0.097|
|0.110|100,000|42.78|0.9997268|0.99914|0.0011|

At 0.095 and 0.11 the respective 99% radii are approximately $60940$ and $11290$ in these length units. Both are still accelerating at the closer spacing and effectively terminal at the larger one. At 0.08 neither spacing yields a terminal wall. The spacing dependence follows from curvature as well as drag.

### Verification and applicability

[wall.py](../wall.py) separates the reflected integral analytically and integrates the high-momentum tail with $p/(dT)=z+t^2$. Its 96-node integration with Radau evolution is compared with 48 nodes and looser tolerance. [envelope.py](../envelope.py) redoes the pressure using $p/m=\cosh u$ above threshold and integrates with DOP853. See [primary output](../wall.txt) and [independent checks](../envelope.txt). Both approaches give the quoted thresholds. The high-boost extrapolation is conditional on the specified one-particle interface and reservoir assumptions.

Earlier [dilaton work](https://arxiv.org/pdf/2507.01191#page=11) treats ballistic pressure and collisions. [Hydrodynamic obstruction](https://arxiv.org/abs/2401.05911) is a separate way to get a finite-speed maximum, and [large enthalpy jumps](https://arxiv.org/abs/2312.09964) affect steady flow. Here above-barrier wave reflection and transmission already yield a pair of roots without a heated shock. Finite wall thickness, transition radiation, strongly coupled hadronization or returning fluid can change the force law and require recomputing the roots. The model gives no universal speed for real QCD.
