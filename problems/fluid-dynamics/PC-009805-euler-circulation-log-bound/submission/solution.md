# PC-9805 · A logarithmically relaxed signed-circulation obstruction to anomalous energy in 2D Euler

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp vorticity integrability threshold for energy conservation in 2D Euler](https://openrsi.foundation/openrsi-physics/commons/p/PC-009805/)

**Partial result**

If the signed vorticity integral on every disk of radius r is uniformly O(r^{2−2/(3−p)}[log(e/r) log log(e²/r)]^{1/(3−p)}), kinetic energy is constant. More generally the bound can use any slowly growing dyadic weight whose reciprocals have divergent sum. The proof yields a weighted summability estimate for absolute scale fluxes.

The condition allows sign cancellation and logarithmic growth beyond the pointwise critical power. It imposes an extra hypothesis and does not exclude solutions with stronger circulation concentration. A stationary shear verifies that the condition applies to vorticities outside L^{3/2}.

## A signed-circulation criterion

Let $1<p<3/2$ and take a distributional solution as in the question. Set
$$
 \gamma=\frac{2}{3-p},\qquad \beta=2-\gamma.
$$
Take positive nondecreasing weights $W_j$, $j\ge0$, such that $W_{j+1}/W_j\to1$ and $\sum_j W_j^{-1}=\infty$. Suppose for almost every time, every center, and $2^{-j-1}<r\le 2^{-j}$,
$$
 \left|\int_{B_r(x)}\omega(y,t)\,dy\right|
       \le C r^\beta W_j^{1/(3-p)}. \tag{1}
$$
Then kinetic energy is constant. In particular $W_j=(j+2)\log(j+2)$ works. Any anomalous solution must violate (1) for **every** such weight. The absolute value is outside the integral.

### From circulation to annular blocks

Use a smooth radial dyadic Fourier partition of unity on nonzero torus frequencies, with blocks $P_j$ supported where $|k|\asymp 2^j$, $j\ge0$. For example use a low-pass cutoff equal to one on the unit ball and zero for $|k|\ge 2$, and successive differences of its dilations, retaining only nonzero frequencies in the initial block. Put
$$
 M_j=2^{\gamma j}W_j^{1/(3-p)} .
$$
I claim $\|P_j\omega(t)\|_\infty\lesssim M_j$. The initial block follows from the given $L^p$ bound. The other kernels are periodizations of $2^{2j}K(2^j x)$ with $K$ radial Schwartz, by Fourier coefficients. In the convolution integrate over the plane against the periodic extension. For radii $r\ge1$, the signed disk integral is bounded by $C(1+r)^2$ by the uniform $L^p$ bound and periodicity. At smaller radii use (1). Integrating in radius by parts bounds the convolution by
$$
 2^{3j}\int_0^\infty |K'(2^j r)|\left|\int_{B_r(x)}\omega\right|dr .
$$
The boundary terms vanish. For $v=2^j r\le1$, the weight factor is at most $C W_j^{1/(3-p)}v^{-\eta}$ for any fixed $\eta>0$, since ratios tend to one. For $v\ge1$ and $r\le1$ use monotonicity. Taking $0<\eta<\beta$ and using rapid decay gives the claim, including the tail $r\ge1$.

### Summing the critical envelopes

All norms in this step are spatial at a fixed time. Split $\omega$ into the parts $f_j,g_j$ where respectively $|\omega|\le M_j$ and $|\omega|>M_j$. The triangle inequality gives
$$
 |P_j\omega|^3\lesssim |P_jf_j|^3+ M_j^2|P_j g_j|.
$$
Indeed if the low term is less than half the total amplitude, the high term dominates half the total and the other two powers are bounded by the envelope. Uniform kernel $L^1$ bounds now give
$$
 \sum_j \frac{\|P_j\omega\|_3^3}{M_j^{3-p}}
 \lesssim\int\left(
 |\omega|^3\sum_{M_j\ge|\omega|}M_j^{p-3}
 +|\omega|\sum_{M_j<|\omega|}M_j^{p-1}\right)
 \lesssim\int|\omega|^p . \tag{2}
$$
Both geometric sums use $M_{j+1}\ge2^\gamma M_j$, and the second requires $p>1$.

The spatial mean of $u$ is constant by the equation. Write $u_j=P_j u$ and $a_j=2^{j/3}\|u_j\|_3$. On the block, inversion of curl and divergence gives $\|u_j\|_3\lesssim 2^{-j}\|P_j\omega\|_3$ by a smooth enlarged annular cutoff of the Biot–Savart multiplier, whose kernel has this $L^1$ bound by scaling and periodization. Since $M_j^{3-p}=2^{2j}W_j$, (2) implies
$$
 \sum_j \frac{a_j^3}{W_j}\lesssim\|\omega\|_p^p . \tag{3}
$$
In particular the velocity series converges absolutely in spatial $L^3$ uniformly in essential time norm, since $W_j$ is subexponential.

### Absolute fluxes and the divergent series

Let $u^{(q)}$ be spatial smoothing by a unit-mass smooth nonnegative kernel at radius $\ell=2^{-q}$ supported in the disk of this radius. Put
$$
 A_q=\sum_{j\ge0}2^{-|j-q|/3}a_j .
$$
For $|h|\le\ell$, the block increment is bounded in $L^3$ by $C\min(1,2^j\ell)\|u_j\|_3$ using the enlarged cutoff derivative estimate. Hence
$$
 \sup_{|h|\le\ell}\|\delta_h u\|_3\lesssim\ell^{1/3}A_q,\quad
 \|\nabla u^{(q)}\|_3\lesssim\ell^{-2/3}A_q,\quad
 \|(u\otimes u)^{(q)}-u^{(q)}\otimes u^{(q)}\|_{3/2}
       \lesssim\ell^{2/3}A_q^2 .
$$
The second bound uses zero integral of the differentiated kernel and the third follows by writing the commutator as the average tensor square of increments minus the tensor square of their average.

The spatial integral of the contraction of the gradient and this commutator gives the derivative of the smoothed energy $E_q=\|u^{(q)}\|_2^2/2$. This follows by smoothing the projected Euler equation, testing by $u^{(q)}$ and integrating by parts. For fixed $q$ the right side of the smoothed projected equation is bounded in $L^2_x$ uniformly in time by the $L^1_x$ bound on $u\otimes u$ and smoothing, so the chain rule is legitimate. Thus $|E_q'|\lesssim A_q^3$.

By convexity and geometric summation,
$$
 \sum_q\frac{A_q^3}{W_q}\lesssim
 \sum_j a_j^3\sum_q\frac{2^{-|j-q|/3}}{W_q}
 \lesssim\sum_j\frac{a_j^3}{W_j}.
$$
Indeed $W_j/W_q\le C2^{|j-q|/6}$. Integrating (3) yields
$$
 \sum_q W_q^{-1}\int_0^T|E_q'(t)|\,dt<\infty.
$$
The divergent reciprocal series forces a subsequence along which the total variation tends to zero. Approximate identity convergence at almost every time proves the assertion for the energy as an a.e. defined function. The natural strongly continuous representative has the same conclusion at every time. Indeed each Fourier coefficient has a Lipschitz representative by the projected equation, and (3) gives uniformly summable $L^2$ block tails, first almost everywhere and then for continuous finite block sums, hence a uniform $L^2$ limit.

### The additional test reaches outside the known integrability condition

For example let $2/3<a<1/p$ and take a periodic shear $u=(U(y),0)$ where $U'$ is $|y|^{-a}$ on $(-\pi,\pi)$ minus its spatial average. This bounded stationary distributional solution has vorticity in $L^p$ and outside $L^{3/2}$. Even the absolute integral over any radius-$r$ disk is $O(r^{2-a})$, so (1) holds with constant weight because $a<1<\gamma$. This only illustrates the range. The $L^p$ bound alone gives power $2-2/p<\beta$, leaving a genuine gap to the sharpness question.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009805/)

[PC-009805, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/490.json) · [Bruè, Colombo and Kumar](https://arxiv.org/abs/2408.07934) · [Huysmans](https://arxiv.org/abs/2612.05928) · [Cheskidov, Constantin, Friedlander and Shvydkoy](https://arxiv.org/abs/0704.0759)

## Prior work on this problem

Bruè, Colombo and Kumar construct nonconservative solutions at small p>1. Huysmans proves conservation at the spacetime 3/2 threshold. The dyadic flux method is classical. The additional estimate here uses amplitude splitting at a geometrically growing envelope and a divergent reciprocal weight, giving a signed-circulation test below that threshold. No matching issue was found.
