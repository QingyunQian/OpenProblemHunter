# PC-90460 · A power-law window of non-Gaussian advantage and the thermal Hessian at every block length

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90460) · [Proposal #3600](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) · Partial solution

Consider the thermal attenuator in the question, with fixed transmissivity $`\eta>1/2`$ strictly below 1, $p=1-\eta$, $d=p/\eta$ and bath occupation $\nu\downarrow0$. Write $`G_E`$ for the supremum per use of coherent information over **all Gaussian blocks** at mean energy at most $E$, $`I(E)`$ for the one-mode thermal value and $`Q_E`$ for unassisted quantum capacity. Use nats in the proof and divide rates by $\ln 2$ for qubits.

## Results

Take $`0<\alpha<1`$ and put

$$
d_*(\alpha)=\frac{\alpha^\alpha}{(1+\alpha)^{1+\alpha}}.
$$

1. If $`d>d_*(\alpha)`$, then for any fixed $`K>0`$ and all sufficiently small $`\nu>0`$,

   ```math
   Q_E>G_E\qquad (0<E\le K\nu^\alpha).
   ```

   In particular the upper end can be arbitrarily large **relative to the bath**. Above the optimal Gaussian activation energy $`e_\nu=\Theta_\eta(\nu)`$, a single mode suffices. The gain there is at least $`c_0 E^j\ln(1/E)`$ with a fixed integer $j$ and $`c_0>0`$ independent of noise and energy in this band. At smaller energies multiply the active-mode gain at $`e_\nu`$ by $`E/e_\nu`$. For example $\eta=3/5$, $\alpha=1/2$ permits $j=12$.
2. At $e=K\nu^\alpha$, if $`d<d_*(\alpha)`$, every nonzero energy-preserving trace-zero perturbation of a thermal product with finite weighted norm as specified below gives strictly **negative** coherent-information curvature, at every finite block length. The assertion concerns the quadratic form, with actual two-sided perturbations in particular covered. It does not rule out a nonlocal improvement in state space.
3. At $`d=d_*(\alpha)`$, for small noise, $`K<p^{\alpha-1}`$ gives strict one-mode improvement at that energy and $`K>p^{\alpha-1}`$ gives the negative-curvature conclusion. We also give an exact sign test along this scaling including equality of the constants.

These are an achievable lower bound and a local obstruction. The exact capacity outside known solvable regions remains open.

## Relation to prior work

We use [Zhuang, arXiv:2612.27473v1](https://arxiv.org/pdf/2612.27473v1), especially Proposition 1 (the Gaussian envelope), (G.2)–(G.3) (normal modes and relative entropies), (G.11)–(G.15) and (G.20) (metric and one-sided displacement derivatives). That work proves advantage at signal energy equal to the bath for a range of transmissivities, including an unequal-shift construction on active modes. We extend to mixed derivatives, diagonalize the block quadratic form, prove a converse uniform in degree and block length, and find the power-law boundary. The positive side alone needs only one-sided derivatives. No Gaussian optimality assumption for the unrestricted problem is made.

## 1. Orthogonal coordinates

For the one-mode thermal reference $`\tau_x`$ of mean $`x>0`$ put $`q_x=x/(1+x)`$, $`\beta_x=-\ln q_x`$, $`s_x=\sqrt{x(1+x)}`$. On a faithful product reference $\sigma$ use

$$
W_\sigma(X)=\|\sigma^{-1/4}X\sigma^{-1/4}\|_2^2,\qquad
 B_\sigma(X)=\sum_{mn}\frac{|X_{mn}|^2}{\sqrt{\sigma_m\sigma_n}}F(\ln\sigma_m-\ln\sigma_n),\qquad
F(y)=\frac{y}{2\sinh(y/2)},\quad F(0)=1.
$$

Here the norm is Hilbert–Schmidt in the first formula. The second is the entropy Hessian metric. If $X=X^\dagger$ is traceless with $-\delta\sigma\le X\le\delta\sigma$, $`0<\delta<1`$, then

$$
\frac{B_\sigma(X)}{2(1+\delta)}\le D(\sigma+X\Vert\sigma)\le \frac{B_\sigma(X)}{2(1-\delta)}.
$$

This is (G.12), and the same order bounds survive applying any channel. Two-sided physical directions have finite $W$ by writing $X=\sigma^{1/2}A\sigma^{1/2}$ with bounded $A$ and using Schatten Hölder. At unchanged total energy the change in coherent information equals $`D_Z-D_B`$ for the environment and receiver relative to their thermal outputs by (G.3).

Write $`T_x(z)`$ for $`\tau_x`$ displaced by amplitude $z$. An orthonormal basis in $W$ is

$$
L^x_{jk}=\left.\frac{s_x^{(j+k)/2}}{\sqrt{j!k!}}\partial_z^j\partial_{\bar z}^k T_x(z)\right|_{z=0},\qquad j,k\ge0.
$$

Indeed the inner product of the displaced states in $W$ is
$`\exp((\bar z w+z\bar w)/s_x)`$. To see this, integrate coherent projectors $`|u\rangle\langle u|`$ with density $`(\pi x)^{-1}\exp(-|u-z|^2/x)`$, and likewise for $w,v$. The weighted inner product of the two projectors is
$`(1+x)\exp[-|u|^2-|v|^2+(\bar u v+u\bar v)/\sqrt{q_x}]`$.
The Gaussian precision matrix has diagonal $`1/q_x`$ and off-diagonal $`-1/\sqrt{q_x}`$, with inverse of diagonal $x$ and off-diagonal $`x\sqrt{q_x}`$. Integration gives the claimed kernel, and coefficient comparison gives orthonormality (the first argument is conjugate linear).

For completeness, the weighted coherent projector has Hilbert–Schmidt norm $`\sqrt{1+x}\exp[(1/\sqrt{q_x}-1)|u|^2]`$, integrable against each displaced density even with any exponential linear tilt. This proves analytic expansion in the two real displacement coordinates in the weighted space. Orthogonality to all derivatives implies orthogonality to all displacements. Uniqueness of the two-dimensional Laplace transform of the Gaussian-weighted pairing then gives zero pairing with every coherent projector by continuity. After conjugation by the inverse fourth powers these are positive multiples of coherent projectors at $`q_x^{-1/4}u`$. Expanding the coherent diagonal of a Hilbert–Schmidt operator in $u,\bar u$ recovers every matrix element, proving density. The tensor products give the multimode bases.

Phase covariance fixes the number shift $j-k$. On such a subspace the metric $B$ equals $W$ times $`F((j-k)\beta_x)`$. For products the signed arguments add before applying $F$. The constant coefficient is the trace.

## 2. Exact spectrum of the comparison

Take input energy $e$ per mode, receiver occupation $b=\eta e+p\nu$ and complementary occupations $c,f$ in the diagonal basis. In the notation of (G.2),

$$
D=\sqrt{[1+pe+(1+\eta)\nu]^2-4\eta\nu(1+\nu)},\quad
 c,f=\frac{D-1\ \pm p(e-\nu)}2,\quad
 \cosh^2r=\frac{1+c+\nu}{D},\quad
\sinh^2r=\frac{\eta\nu(1+\nu)}{D(1+c+\nu)}.
$$

Use $`B=\beta_b`$, $`C=\beta_c`$, $`H=\beta_f`$ as scalars, distinct from the subscripted metric. Define

$$
a=d\frac{s_b}{s_c}\cosh^2r,\qquad u=d\frac{s_b}{s_f}\sinh^2r.
$$

For a product basis element let $j,k$ now be the **totals** of its two derivative orders. The ratio of environment to receiver metric is exactly

$$
R_{jk}=\sum_{i=0}^j\sum_{\ell=0}^k
 \binom ji\binom k\ell a^{j+k-i-\ell}u^{i+\ell}
\frac{F((j-k)C-(i-\ell)(C+H))}{F((j-k)B)}. \tag{1}
$$

To verify it, the receiver displacement is $\sqrt\eta z$ and the complementary displacements are $`-\sqrt p\cosh(r)z,\sqrt p\sinh(r)\bar z`$ up to immaterial phases. The receiver squared coefficient is $`(\eta s_e/s_b)^{j+k}`$. In one mode, allocating $i,\ell$ derivatives to the second complementary mode leaves the basis indices $`(j-i,k-\ell)`$ and $`(\ell,i)`$. The product rule with the factorial normalizations gives the binomials in (1) after squaring and dividing by the receiver coefficient. The output indices uniquely determine the input orders and the allocation. Thus images of different basis elements are orthogonal for both metrics, including in degenerate shift sectors. In blocks the allocation weights convolve by the binomial theorem.

This expansion extends by continuity. In $W$ the sum of squared complementary coefficients is $`[p s_e(\cosh^2r/s_c+\sinh^2r/s_f)]^{j+k}`$. For the regimes used here, $e\to0$ with $e/\nu$ bounded below by a positive constant. The base tends to $`\sqrt p<1`$ since $c\sim pe$, $f\sim p\nu$ and $\sinh^2r\sim\eta\nu$. The receiver base has limsup at most $`\sqrt\eta<1`$. Hence both maps are bounded on the weighted spaces for sufficiently small noise. The identities for individual derivatives follow by trace-norm differentiation, and $W$ convergence implies trace-norm convergence by Hölder. This identifies the extended maps with the channels. Since $`B_\sigma\le W_\sigma`$, termwise summation of the metric follows.

## 3. A uniform test even for orders tending to infinity

For the converse fix $e=K\nu^\alpha$. Write $`L=\ln(1/\nu)`$ and define

$$
A=a e^{(B-C)/2}=\frac{d(1+b)\cosh^2r}{1+c},\qquad
U=u e^{(B+H)/2}=\frac{d(1+b)\sinh^2r}{f}.
$$

Here and below, $e$ in exponential notation is the natural base. Set

$$
t=\frac{C}{C+H},\quad
 \epsilon=\frac{\ln(HU/(CA))}{C+H},\quad s=\frac12-\epsilon,\qquad
 P=A\exp(\epsilon C)+U\exp(-\epsilon H)
   =\left(\frac A{1-t}\right)^{1-t}\left(\frac Ut\right)^t,\quad
N=\exp(-B/2)(a\exp(sC)+u\exp(-sH)).
$$

We have $B,C\sim\alpha L$, $H\sim L$, $A\to d$, $U\to1$,
$`\epsilon L\to\lambda=\ln(1/(\alpha d))/(1+\alpha)>0`$, $a\to\sqrt d$, $u\to0$, and $`N\to\exp(-\alpha\lambda)<1`$. In particular $`0<\epsilon<1/2`$ eventually.

**If $`P>1`$**, take $k=0$, $i=\lfloor jt\rfloor$. Then $`z=jC-i(C+H)\ge0`$. Since $`F(z)\ge\exp(-z/2)`$, (1) gives

$$
R_{j0}\ge\binom ji A^{j-i} U^i\frac{1-\exp(-jB)}{jB}.
$$

At fixed noise the right side has $`j`$-th root tending to $P$. Hence some finite $j$ wins. Pair the direction with its adjoint and truncate in the input photon basis. Both operations preserve the strict comparison for sufficiently large cutoff by orthogonality and continuity. The finite shift is off diagonal, so a small real multiple added to $`\tau_e`$ preserves energy and positivity. The metric estimate in §1 gives a strict gain.

**If $`P\le1`$**, we show $`R_{jk}<1`$ for all $`j+k>0`$ once the noise is sufficiently small. By symmetry assume $j\ge k$. For $j=k$ use $`R_{jj}\le(a+u)^{2j}`$. For $`h=j-k>0`$ tilt each weight in (1) by $`\exp(hB/2-sz)`$ where $`z=hC-(i-\ell)(C+H)`$. These weights sum to $P^j N^k$. The multiplier left over is

$$
\frac{1-\exp(-hB)}{hB}\exp(sz)F(z)
\ \le\ \frac{1+1/(\exp(1)\epsilon)}{hB}.
$$

Indeed at negative $z$ the exponential and $F$ are at most one, and at nonnegative $z$ use $`z/(1-\exp(-z))\le1+z`$. Thus $`R_{jk}\le M N^k/h`$ for some fixed $M$. This leaves just finitely many $`(h,k)`$, uniformly in block length and noise, since $N$ is eventually bounded away from one on the low side.

For each remaining fixed pair, tilted terms with $`\ell>0`$ vanish in the limit because their $\ell$ factor contains $`u\exp(-sH-B/2)\to0`$. For $\ell=0$, $z\le hC$. At nonnegative $z$ the leftover multiplier is at most $`(1+hC)/(hB)\to1`$, and at negative $z$ it tends to zero. For $i=\ell=0$ it tends to $`\exp(-h\alpha\lambda)<1`$ and the tilted weight has strictly positive limit. Hence along any sequence with $P\le1$ the limsup of the ratio for each such pair is strictly below one. This proves the test, including the case where $P$ approaches one. Orthogonality and the nonzero receiver coefficients transfer the strict inequality to every nonzero trace-zero direction of finite $W$. No uniform lower bound on the loss for normalized perturbations is claimed.

**Boundary.** As $\nu\to0$, $`t\to t_0=\alpha/(1+\alpha)`$. The limiting $P$ exceeds one exactly when $`d>(1-t_0)t_0^{t_0/(1-t_0)}=d_*(\alpha)`$. In the critical case, $`A=d+O(e+\nu)`$ and $`U=1+O(e+\nu)`$ by the normal-mode formulas and $`f(1+c)=p\nu(1+e)`$. In $\ln P$ the derivative with respect to $t$ tends to $`\ln(1/(\alpha d))>0`$. Also

$$
C-\alpha H=(1-\alpha)\ln(1/p)-\ln K+o(1),\qquad
t-t_0=\frac{C-\alpha H}{(1+\alpha)(C+H)}.
$$

This yields the stated prefactor test. At equality the displayed finite-noise formula for $P$ still decides the quadratic comparison for all sufficiently small noise. Here $`e/e_\nu\to\infty`$, so $`G_e=I(e)`$ by Proposition 1 of the cited work.

## 4. Uniform finite-degree gain on the positive side

Assume $`d>d_*(\alpha)`$. In the entire band $`e_\nu\le e\le K\nu^\alpha`$, $`e_\nu\sim x_*\nu`$ with $`0<x_*<\infty`$ by the same Proposition 1. Thus $A\to d$, $U\to1$, $C/B\to1$ and $`H/B\le 1/\alpha+o(1)`$ uniformly. Choose a rational $`r_0`$ slightly below $`t_0`$ with

$$
(d/(1-r_0))^{1-r_0}(1/r_0)^{r_0}>1.
$$

Set $`i=r_0 j`$ for a large fixed multiple $j$ of its denominator. The exact $i$ term in $`R_{j0}`$ is

$$
\binom ji A^{j-i} U^i
\frac{z}{jB}\frac{1-\exp(-jB)}{1-\exp(-z)},\quad z=(j-i)C-iH.
$$

Its uniform lower limit is at least $`\binom ji d^{j-i}[1-(1+1/\alpha)r_0]`$, which exceeds one with fixed slack for large enough $j$ by Stirling. In the stated example $j=12,i=3$ give $`220(2/3)^9/4>1.43`$.

For the normalized Hermitian sum $`(L^e_{j0}+L^e_{0j})/\sqrt2`$, the receiver metric equals $`(\eta s_e/s_b)^jF(jB)=\Theta(e^{j/2}\ln(1/e))`$ uniformly. Truncate both shifts to lower photon index $m\le j$. By (G.13) the discarded squared $W$ norm is the tail of $`\binom{m+j}j(1-q_e)^{j+1}q_e^m`$, hence $`O(e^{j+1})`$. The bounds in §2 and the triangle inequality for the square roots of the metrics preserve fixed slack in the ratio. For the truncated $X$, the operator norm of $`\tau_e^{-1/2} X\tau_e^{-1/2}`$ is $`O(e^{-j/4})`$ by the same explicit coefficients. Scale $X$ by a sufficiently small fixed constant times $e^{j/4}$ so that the relative order bound $\delta$ satisfies $`(1+\delta)/(1-\delta)`$ strictly below the retained ratio with fixed slack. Section 1 now gives the asserted lower bound on the gain, with a physical state of exactly the desired energy.

For $`E<e_\nu`$, allocate the improved input at $`e_\nu`$ on $`\lfloor n E/e_\nu\rfloor`$ modes and vacuum elsewhere. Divide by $n$ and pass to the limit. The Gaussian envelope is exactly the analogous time sharing of the thermal state, so the strict gain survives for every positive budget. This construction uses no side communication.

## Checks

Run `python3 check.py` with the Python standard library. The script checks the Gram matrix via a Fock expansion, the two-mode allocation identity by separate summation, the tilted bounds and the example. The numerical checks in `check.txt` illustrate the formulas. The proof of the asymptotic statements does not use a floating-point threshold.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
