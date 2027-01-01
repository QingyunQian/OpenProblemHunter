# PC-4685 · Global attraction up to the first Hopf boundary for Nicholson feedback just beyond the delay-independent regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does local stability imply global stability in Nicholson's blowflies equation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-004685/)

**Partial result**

Every strictly positive history converges to the positive equilibrium in this strip if the linearization has no root with positive real part. The allowed delay in mortality units reaches the exact first Hopf value, of order (log(p/δ)−2)^(-1/2).

The strip is existential. The proof is uniform as δ tends to infinity along the stability boundary but the time to enter the trapping interval need not be uniform. Values farther from log(p/δ)=2 remain unresolved here.

## A strip reaching the exact local threshold

Write $b=\log(p/\delta)=2+\varepsilon$, $r=1+\varepsilon$, and $X=ax$. I prove that for some absolute $\varepsilon_0>0$, if $0<\varepsilon<\varepsilon_0$ and
$$
 \delta\le \frac{\arccos(-1/r)}{\sqrt{r^2-1}}, \tag{1}
$$
then $X(t)\to b$ for every strictly positive continuous history. The right hand side is asymptotic to $\pi/\sqrt{2\varepsilon}$. Condition (1) is necessary for local asymptotic stability. Indeed in mortality time the characteristic equation is $z+1+r e^{-\delta z}=0$, with positive-frequency crossings at $z=i\sqrt{r^2-1}$ and delays given by adding $2\pi j$ to the numerator in (1). At each crossing $\Re(d\delta/dz)=\Re[-1/(z(1+z))-\delta/z]>0$, so the first unstable pair cannot be removed by later crossings.

### 1. Trapping uniformly in the delay parameter

Write $F(X)=Xe^{b-X}$, so $X'=\delta(-X+F(X(t-1)))$. Positivity and the integrating factor give $U=\limsup X\le M=e^{b-1}$. Also $l=\liminf X>0$. Indeed once the delayed and present values are bounded above by $M+1$, choose $c>0$ below a full history segment and small enough that $F([c,M+1])\subset(c,\infty)$, using unimodality. The solution cannot cross $c$ downwards.

The integrating factor gives $l\ge\min_{[l,U]} F$ and $U\le\max_{[l,U]}F$. In particular $l\le b\le U$ by the sign of $F(X)-X$. Near $b=2$, $F(M)>1$, since $F(M)=\exp(2b-1-M)$. Thus $l>1$, since otherwise both $F(l)$ and $F(U)$ exceed $l$. Now $F$ is decreasing on the limiting interval and $l\ge F(U)$, $U\le F(l)$ imply $U\le F(F(U))$.

These constraints force $l,U\to2$ as $\varepsilon\downarrow0$, uniformly in $\delta$ and the choice of trajectory. Pass to a convergent subsequence of endpoints. At $b=2$, for $X=2+s>2$ one has $X+Xe^{2-X}>4$, since $\log((2+s)/(2-s))>s$ for $0<s<2$, and the inequality is immediate for larger $s$. Thus $F(F(X))<X$ for $X>2$. This forces $U=2$ and then $l=2$ in the limit.

Consequently, given any sufficiently small fixed $\rho>0$, by shrinking the strip we may work after a trajectory-dependent time with $|y|=|X-b|\le\rho$. Write
$$
 y'/\delta+y=-h(y(t-1)),\quad
 h(y)=b-(b+y)e^{-y}=ry-\tfrac{\varepsilon}{2}y^2-\tfrac{1-\varepsilon}{6}y^3+O(y^4).
$$

### 2. A linear multiplier that includes equality

Put $P(\omega)=e^{-i\omega}/(1+i\omega/\delta)$. I claim that under (1), in a sufficiently small strip, there is $q\ge0$ with
$$
 \Re[(1+iq\omega)P(\omega)]\ge-1/r \qquad (\omega\in\mathbb R). \tag{2}
$$
For large $\delta$, write $A=(1+\omega^2/\delta^2)^{-1/2}$ and $\varphi=\omega+\arctan(\omega/\delta)$. Let $w>0$ satisfy $\varphi(w)=\pi$ and take $q=(\delta^2+w^2+\delta)^{-1}$. The left side is $A(\cos\varphi+q\omega\sin\varphi)$, with derivative zero at $w$. On $[0,3\pi/2]$ it converges in $C^2$ to $\cos\omega$, and $w\to\pi$. Thus $w$ gives the minimum there by strict convexity in a fixed neighborhood and a strict gap outside. For $\omega\ge3\pi/2$, its modulus is bounded by the decreasing function $A\sqrt{1+q^2\omega^2}$. Already at $3\pi/2$ this is less than $A(w)$ for large $\delta$, as follows by squaring and using $q=O(\delta^{-2})$, $w<\pi$. By evenness the minimum is $-A(w)$. Condition (1) says $\delta\sqrt{r^2-1}\le w$, on applying $\varphi$, giving (2).

For $0<\delta\le\delta_0$ with $\delta_0$ any fixed cutoff covering the remaining range, take $q=0$. The infimum of $\Re P$ is uniformly greater than $-1$. Otherwise $|\omega|/\delta\to0$ and $\omega\to0$ along a sequence, forcing $P\to1$. Shrink the strip once more.

### 3. Finite intervals and the cubic error

Take a late interval $[A_0,B]$, with $B>A_0+2$, and extend $y,h(y)$ by zero outside it, denoting the resulting functions by $Y,H$. Throughout, endpoint constants may depend on the fixed solution and parameters but not on $B$. The causal solution $Z$ with Fourier transform $-P\widehat H$ agrees with $y$ on $[A_0+1,B]$ up to an exponentially decaying transient. On the first unit interval the functions and their derivatives are bounded. By (2) and Plancherel,
$$
 \int H(Z+qZ')\le \frac1r\int H^2.
$$
Replacing $Z$ by $y$ costs $O(1)$, and $\int h(y)y'$ is an endpoint difference. Hence
$$
 \int_{A_0}^B (yh(y)-h(y)^2/r)\le O(1). \tag{3}
$$
All integrals in (3) are on the original time interval, with no endpoint distribution multiplied by a discontinuous test. The integrand is bounded below by $\varepsilon y^3/2+c_0 y^4$ with an absolute $c_0>0$ for small $\rho,\varepsilon$. This follows by writing it as $h(y)(ry-h(y))/r$. A pointwise sector bound fails on one side of zero.

To handle the sign, use a smooth real even $2\pi$-periodic Fourier multiplier $J$ supported within $\pi/4$ of odd multiples of $\pi$, equal to one within $\pi/8$. Its absolutely summable Fourier series gives a bounded operator on every $L^p$ by summing integer translations. On the support of $1-J$,
$$
 |1+i\omega/\delta+r e^{-i\omega}|\ge c>0
$$
uniformly for small $\varepsilon$, by the real part alone. Moreover its reciprocal there is bounded by $C/(1+|\omega|/\delta)$ by the triangle inequality at large ratios. The truncated differential equation, in distributions, is
$$
 (1+\partial_t/\delta)Y+rY(t-1)
 =(rY-H)(t-1)+E_{\rm end}.
$$
The last term consists of bounded functions on endpoint intervals of length one and two bounded point masses, from cutting $Y$. Its Fourier transform is uniformly bounded in $B$. Therefore
$$
 \|(1-J)Y\|_2\le C(\varepsilon+\rho)\|Y\|_4^2+O(1), \tag{4}
$$
with absolute coefficient $C$ and an endpoint term finite for each fixed $\delta$ by square integrability of the reciprocal bound.

Three frequencies in the support of $J$ cannot sum to zero, since three odd multiples of $\pi$ sum to an odd multiple and $3\pi/4<\pi$. Thus $\int(JY)^3=0$, first for smooth compactly supported inputs by Fourier inversion, then by $L^3$ approximation. Factoring the difference of cubes, applying Hölder and (4), gives
$$
 \left|\int Y^3\right|
 \le C'(\varepsilon+\rho)\|Y\|_4^4+O(1)\|Y\|_4^2 .
$$
The coefficient $C'$ is independent of $\delta$. Choose $\rho$ and the strip small enough to absorb the fourth-power term in (3), and then use Young's inequality for the endpoint term. We obtain $\sup_B\int_{A_0}^B y^4<\infty$. The bounded derivative for each fixed equation implies $y(t)\to0$.

No decay gap in (2) was used, so the proof includes the first imaginary-root boundary. It does not treat arbitrary $b>2$ outside this strip.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004685/)

[Official PC-004685](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/234.json) · [Liz et al., §2.1, Theorem 2.1 and Fig. 2.1](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf) · [Röst and Wu, trapping arguments](https://www.math.u-szeged.hu/~rost/papers/Rost2007ProcRSocAWu.pdf)

## Prior work on this problem

The sufficient inequality in Liz et al., Theorem 2.1, gives a logarithmically growing delay scale near log(p/δ)=2. I use the exact linear boundary and control the signed cubic term in an integrated sector inequality by excluding resonant triples near all odd harmonics. The all-state search returned no matching solution.
