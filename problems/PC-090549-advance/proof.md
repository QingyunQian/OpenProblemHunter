# Full-mode local reachability of the step-driven oscillator for T greater than 3π over 2

[PC-90549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90549) · [Prior result #4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/240c4445ceab665818400192e452ccbb31cc2ff3/problems/PC-090549-oscillator-projection)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For every T>3π/2 the answer is affirmative, including phase. In fact the endpoint covers a physical unit-sphere neighborhood in the larger space X=D(H^{3/4}). The control cost is O(sqrt(distance in X)). This upgrades the projected reachability of #4838. We leave π<T≤3π/2 open.

## Argument

We use the notation and analytic estimate of [#4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838), in the setting motivated by [Boussaïd and Duca](https://arxiv.org/abs/2504.16641). We work in interaction coordinates. Write $J=j+1$, $K=k+1$, $M_{jk}=\langle\phi_j,\mu\phi_k\rangle$ and $b_j=M_{j0}$. All spaces of controls are real. Use the local endpoint chart
$$
 F(u)=(\arg P_0(u),(J^{3/4}P_j(u))_{j\ge1}),\qquad
 P(u)=e^{iHT}\psi(T).
$$
The target is $\mathbb R\oplus\ell^2(\mathbb N_{>0},\mathbb C)$ as a real space. Normalization restores the ground modulus. Since $|b_j|\le C J^{-3/4}$ the requested Y embeds continuously into X, with squared X norm $\sum J^{3/2}|z_j|^2$.

### Inputs

F is analytic into this chart near zero, with bounded first three derivatives on a smaller ball. To recall why, the Volterra integral with integrand $e^{-iH(t-s)}u(s)\mu z(s)$ is bounded into $C_t X$ by $C_T\|u\|_2\|z\|_{C_t X}$. On comparable dyadic frequency blocks this follows by boundedness of the step multiplier on physical space and bounded weight ratios. On separated blocks $J^{3/4}|M_{jk}|K^{-3/4}\le C/K$ from the boundary formula below. For fixed k use Fourier Bessel in j on intervals of length π for the time integral, then sum in k with weights $1/K$ by Cauchy–Schwarz in the joint time and index norm. Continuity follows by restricting the time integral to shrinking intervals in interaction coordinates. The Neumann series gives analyticity.

We use the fixed-argument Hermite estimates from #4838 ([DLMF §18.15(v)](https://dlmf.nist.gov/18.15#v)), the lowering formula and the boundary Wronskian
$$
 \theta_j=\pi\sqrt{2j+1}-j\pi/2,\quad
 \phi_j(\pi)=cJ^{-1/4}(\cos\theta_j+O(J^{-1/2})),\quad c=2^{1/4}/\sqrt\pi,
$$
$$
 2(j-k)M_{jk}=\phi'_j(\pi)\phi_k(\pi)-\phi_j(\pi)\phi'_k(\pi),\qquad
 b_j=\phi_0(\pi)\phi_{j-1}(\pi)/\sqrt{2j}\quad(j\ge1).
$$
Thus with $d=c\phi_0(\pi)/\sqrt2>0$,
$J^{3/4}b_j=d\cos\theta_{j-1}+o(1)$. Each $b_j\ne0$ by transcendence of π. The first derivative L has components $-b_0\int u$ and $-iJ^{3/4}b_j\int u(t)e^{2ijt}dt$.

### A control invisible to the first derivative

Fix $\pi/2<a<\min(\pi,T-\pi)$. For $v\in L^2(0,a)$ let Dv be v on this interval, its negative shifted by π on the second interval, zero elsewhere. Then $LD=0$. Use $h=D1$. Define weak rows
$$
 W=\{j\ge m:|\cos\theta_{j-1}|\le\tau\}
$$
for small $\tau<1/4$ and large m. Denote their projection by Q. We prove that $QF''(0)[h,D\,\cdot]$ has a right inverse bounded uniformly for sufficiently small τ and large m.

The ordered double integral for the second derivative gives its excited rows exactly as
$$
 -\int_0^a v(t)e^{2ijt}\sum_{k\ge0}J^{3/4}M_{jk}b_k[A_{j-k}(t)-A_{-k}(t)]\,dt,\qquad
 A_l(t)=\int_t^{t+\pi} h(s)e^{2il(s-t)}\,ds .
$$
Indeed a v pulse followed by h subtracts the tail starting at $t+\pi$ from that starting at t. In the reversed order the prefix difference changes sign. The integer frequencies are essential. Uniformly $|A_l|\le C/(1+|l|)$.

On the weak rows the operator equals
$$
 \left(\frac{id}2\sin\theta_{j-1}\int_0^a v(t)e^{2ijt}w(t)\,dt\right)_{j\in W}
 +\mathcal R v,\qquad
 w(t)=\int_0^a\mathrm{sgn}(\pi/2-|s-t|)\,ds\ge \pi-a .
$$
Here $\limsup_{m\to\infty}\|\mathcal R\|\le C\tau$. We give operator-norm details.

* For $j/2\le k\le2j$ the weighted coefficient $J^{3/4}M_{jk}b_k$ is bounded by $C/(1+|j-k|)$, including the diagonal by contraction. The $A_{-k}$ terms have row norms $O(\log J/J)$, square summable with vanishing tail. In the other terms first keep $|l|=|j-k|\le R$. The discarded operator norm is $O(1/R)$ by Bessel for each fixed l applied to $v A_l$, summing the inverse squares. For fixed nonzero l the coefficient equals
$$
 \frac{\sin(l\pi/2)}{\pi l}\,d\cos(\theta_{j-1}+l\pi/2)+o(1)
$$
by the Wronskian. The diagonal term costs $O(\tau)+o(1)$ by Bessel. Fixed-l errors vanish in norm as m increases. Only odd l remain, with coefficient $-d\sin\theta_{j-1}/(\pi l)$. Summing uses $\sum_{l\ {\rm odd},\,l\in\mathbb Z}e^{2ilx}/l=(i\pi/2)\mathrm{sgn}(\sin 2x)$ in $L^2$ over a period. Integration against h gives the weight w because the negative pulse changes the sign for $s<t$ after folding. The integrated series has absolutely summable uniform bounds.
* For $k>2j$ the separated bound $C/K$ on the weighted coefficient gives row norms $O(1/J)$ for both terms. For $k<j/2$ the same bound gives $O(\log J/J)$ for $A_{j-k}$. For $A_{-k}$ use the refined Wronskian bound on W
$$
 |J^{3/4}M_{jk}b_k|\le C[(\tau+J^{-1/2})/K+1/\sqrt{JK}] .
$$
Indeed the derivative of the high Hermite function has the extra weak factor by lowering. Apply Bessel in j separately to $vA_{-k}$ and sum, obtaining $O(\tau+m^{-1/2})$ by the extra $1/K$. This includes k zero. All estimates first hold for truncations and justify the limiting calculation.

### Interpolation of weak rows

The Fourier map $v\mapsto(\int_0^a v e^{2ijt})_{W}$ has a uniformly bounded real-linear right inverse. To prove this include the negative frequencies by conjugation. Take a nonnegative smooth compactly supported weight on $(0,a)$ strictly positive on a closed interval of length π/2. Exponentials of indices of one parity are orthogonal on that interval, so each parity block of the weighted Gram operator is bounded below uniformly. Opposite-parity weak indices have distance tending uniformly to infinity as m increases. In fact for bounded odd shifts the cosines differ up to sign by a quarter-period shift plus $o(1)$, excluding simultaneous weakness. Opposite signs of indices are already well separated. The cross-block norm tends to zero by the summable Fourier tail and the row and column sum bound. This proves invertibility, and synthesis with the weight gives the desired right inverse, taking real parts for conjugate data. The positive weight w in the derivative and the sine diagonal are bounded away from zero. Therefore first choosing τ small and then m large proves the mixed-derivative claim by a Neumann perturbation. Importantly the inverse bound does not grow with m.

### Closing the nonlinear equation

Write $F(u)=Lu+N(u)$. The complementary derivative $(1-Q)L$ has a bounded right inverse A into controls on $[0,\pi]$ with $QLA=0$, by real Fourier synthesis. Its norm may grow with m, but is finite once m is fixed. Choose B into the kernel of L from the preceding mixed-derivative inverse, so $QF''(0)[h,Bz]=z$ and $\|B\|$ is uniformly bounded. Set
$$
 u=s(h+Bz)+s^2 A y,\qquad s>0 .
$$
For target $s^2 f$, first solve the complementary equation
$$
 y=(1-Q)[f-s^{-2}N(u)] .
$$
For $\|f\|\le1,\|z\|\le1$ the right side tends in $C^1$ in y,z on bounded balls to $(1-Q)[f-F''(0)[h+Bz,h+Bz]/2]$. This is independent of y and uniformly bounded. Hence for fixed m and sufficiently small s it maps a fixed sufficiently large y ball into itself and contracts in y. The fixed point and its z derivative are bounded uniformly as $s\downarrow0$. Substitution into the weak equation gives
$$
 z=Qf-\tfrac12 QF''(0)[h,h]-\tfrac12 QF''(0)[Bz,Bz]+o_{C^1}(1).
$$
Take a small fixed z ball so the quadratic map has Lipschitz constant below 1/4 there, independent of m. Now take m large enough that the constant tail is smaller than one quarter of that radius, possible since the second derivative at the fixed h lies in the chart space. Then take f smaller than one quarter of the radius and s small after all choices. This is a contraction into the ball. Thus a whole ball of radius proportional to $s^2$ is reachable at cost $O(s)$. The phase coordinate was included in the complementary step, and free evolution is isometric on X. This proves the assertion. There is no conflict with meagreness of controls reaching Y from #4838.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
