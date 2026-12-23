# The full subadditive Bogoliubov upper bound after the thermodynamic limit, including Gaussians

The upper half of milestone 4, including momenta where splitting strictly lowers the one-mode energy. I assume an even nonnegative Schwartz interaction with strictly positive Fourier transform. This includes Gaussian interactions, without a rotational symmetry assumption.

For every such potential, density parameter and total momentum, the limsup of the exact thermodynamic infimum in the weak-coupling scaling is at most the subadditive Bogoliubov hull. The proof localizes the third-moment estimate to obtain simultaneous lower bounds for density-mode packet norms, then takes products in a common momentum-invariant cutoff.

## 1. Notation and uniform bounds

Use the periodic Hamiltonian in the question, $`V=L^3`$, $`n/V=\rho/\lambda`$, and the normalized real positive ground vector $`\psi`$. Smoothness and strict positivity on the finite configuration torus follow by elliptic regularity and positivity improvement. Write $`\mathbb E`$ for integration against $`\psi^2`$. Put

```math
N_q=\sum_j e^{iqx_j},\quad F_q=N_q/\sqrt n,\quad e_q=|q|^2/2,\quad
 w_q^2=e_q^2+\rho |q|^2\widehat v(q).
```

All frequencies in finite volume are reciprocal lattice vectors. A vanishing error in the iterated limit means vanishing limsup in absolute value as first $`n\to\infty`$ at each fixed $`\lambda`$, then $`\lambda\downarrow0`$.

Comparison with the constant trial and positivity of the Fourier coefficients give

```math
\|\nabla\psi\|^2/n\le C\lambda,\qquad
 \sum_{q\ne0}\widehat v(q)\mathbb E|N_q|^2\le C n V.
```

Indeed expand the interaction as $`\lambda\sum_q\widehat v(q)(|N_q|^2-n)/(2V)`$, retaining the exact zero mode. All constants for bounded momentum sets can depend on the sets, $`\rho,v`$.

We will also need tails for weights not bounded by $`\widehat v`$. Every unit cube in reciprocal space satisfies

```math
\sum_{q\ {\rm in\ cube}}\mathbb E|N_q|^2\le C(n^2+nV).
```

Enlarge it to a product tent centered at a reciprocal point, supported within bounded distance of that center and bounded below by a fixed positive constant on the cube. Take the tent in lattice indices to be a product of $`(1-|j|/m)_+`$ with $`m`$ a sufficiently large fixed multiple of $`L`$ rounded up. Its inverse Fourier series is nonnegative by the Fejer identity. The translated tent sum of $`|N_q|^2`$ is thus no larger than the centered sum, by expanding in particle pairs and taking absolute values. Use the preceding estimate on the bounded centered set, where $`\widehat v`$ has a positive minimum off and including zero, separating $`N_0=n`$.

## 2. Third moment, with an insertion to be used later

Take real modes $`f=\sqrt2\operatorname{Re}F_q,\sqrt2\operatorname{Im}F_q`$, always averaging the two equally, denoted by a bar. Let $`D=[H,f]`$, $`B=[H,D]`$, $`g=D\psi/\psi`$ and $`G=\psi^{-1}(H-E)\psi`$ acting on functions by conjugation. Thus $`G f=g`$, $`Gg=B\psi/\psi`$, and the Dirichlet form is $`\mathbb E\nabla u\cdot\nabla v/2`$. We have the operator identity

```math
\tfrac12\overline{[B,D]}
 = e_q^3+{3 e_q\over n}\sum_j(q\cdot p_j)^2+
 {\lambda\over 2n}\sum_{i\ne j} W_q(x_i-x_j),\qquad
 W_q(x)=(1-\cos(qx))(q\cdot\nabla)^2v_L(x).
```

Indeed for the complex mode the first commutator is $`\sum_j e^{iqx_j}(q\cdot p_j+e_q)/\sqrt n`$. The second replaces the polynomial by its square and adds $`i q\cdot\nabla_j U`$ inside the same sum, $`U`$ the total potential. Pair with the opposite mode, average both orders of signs, and use $`(z+e)^3-(z-e)^3=6ez^2+2e^3`$. The potential terms are the Hessian of $`U`$ contracted with the two plane-wave vectors, giving the displayed differences.

The potential term differs in $`L^1(\psi^2)`$ from $`\rho |q|^4\widehat v(q)/2`$ by an error vanishing in the iterated limit, uniformly on compact $`q`$ sets. Indeed its multiplier before $`\lambda/(2nV)`$ is the centered second difference

```math
\widehat W_q(p)={H_q(p+q)+H_q(p-q)-2H_q(p)\over2},
 \qquad H_q(p)=(q\cdot p)^2\widehat v(p).
```

At zero it is $`|q|^4\widehat v(q)`$. At nonzero bounded $`p`$ the first estimate of Section 1 for the structure sum gives error $`O_{R}(\lambda)`$ through radius $`R`$. Outside that radius sum the cube bound against a uniform Schwartz envelope to get at most $`C(\rho+\lambda)`$ times a summable tail. The subtracted $`n`$ terms cost $`O(\lambda)`$. This proves the claim, including for Gaussians.

With no insertion the expectation on the left is $`\mathbb E\overline{|\nabla g|^2}/2`$ by skew-adjointness of $`D`$ and $`B\psi=(H-E)D\psi`$. It is bounded uniformly on a fixed compact frequency set. So too is $`\mathbb E\overline{g^2}`$ by Cauchy–Schwarz on the gradients of $`f,g`$, using $`\mathbb E g^2=\mathbb E\nabla f\cdot\nabla g/2`$. We use the usual complex Hilbert space throughout with the real-mode identities evaluated on real vectors.

## 3. Packet geometry in configuration space

Take a finite list of open balls $`P_i`$ of positive radius with closures avoiding zero. Repetitions are allowed. Average uniformly over the reciprocal points of a ball, writing $`\operatorname{av}_i`$. Define

```math
S_i=\operatorname{av}_i |F_q|^2=\operatorname{av}_i\overline{f^2}.
```

Add a control variable $`S_0`$ defined by the same average over a fixed large ball about zero **omitting zero**. Section 1 gives $`\mathbb E S_i\le C`$ for all these variables, uniformly for small coupling and large volume. Each ball contains order $`V`$ modes.

For any fixed smooth compactly supported function $`\chi`$ of these variables, on the positive orthant,

```math
\|\nabla\chi\|_\infty+\|\nabla^2\chi\|_{\infty,{\rm HS}}=o_{n\to\infty}(1)
```

at fixed coupling. Here derivatives are in the full configuration space. We give the details because an individual mode need not concentrate. Wherever the cutoff or its derivatives are active, sums of $`|N_p|^2`$ over any fixed bounded frequency set are $`O_\lambda(n^2)`$, by the control variable and the tent argument of Section 1 applied pointwise, choosing the control ball to contain the centered tents. For the vectors $`a_q=(e^{iqx_j}/\sqrt n)_j`$ the averaged frame operator $`\operatorname{av}_i a_q a_q^*`$ has Hilbert–Schmidt norm squared

```math
{1\over |P_i(L)|^2}\sum_{q,q'\in P_i(L)} |N_{q-q'}|^2/n^2=O_\lambda(1/V),
```

where $`P_i(L)`$ is the finite packet. The same estimate holds for bounded multipliers, real and imaginary parts, and the gradients of the modes, by adding finitely many signs and components. In particular the synthesis map $`c\mapsto\operatorname{av}_i c_q a_q`$ from the averaged square norm to the ordinary Euclidean norm has norm $`O_\lambda(V^{-1/4})`$. This proves smallness of $`\nabla S_i`$ on that set. The Hessian is a sum of an averaged gradient outer product and an average of modes times their Hessians. The latter are block diagonal, each component of the diagonal being a vector of the form bounded multiplier times $`a_q`$ or its conjugate. Apply the same synthesis estimate with squared coefficient average bounded by a multiple of $`S_i`$. This proves the cutoff assertion including $`i=0`$. It also gives

```math
\left\|\operatorname{av}_i F_q^*\nabla F_q\right\|=o(1)
```

there. These estimates are deterministic on the cutoff support.

## 4. A localized sum rule

Take a smooth cutoff $`0\le\chi\le1`$ $`\chi`$ as in Section 3. For a particular packet write brackets for the combined frequency and real-mode average, and put

```math
M=\mathbb E\chi,\quad a=\operatorname{av}_i e_q,\quad b=\operatorname{av}_i e_q w_q^2.
```

We claim, with additive errors vanishing in the iterated limit,

```math
\mathbb E\chi [fg]=a M+o(1),\qquad
 \mathbb E\chi [g^2]\le \sqrt{a b}\, M+o(1).
```

In the first equality integrate by parts against $`G f`$. The mode-pair averaged gradient square divided by two is exactly $`e_q`$ pointwise, and the cross term is negligible by Section 3 and bounded mean squared mode. Integrating by parts once more gives

```math
\mathbb E\chi [g^2]=\tfrac12\mathbb E\chi [\nabla f\cdot\nabla g]+o(1).
```

It remains to bound $`\mathbb E\chi [|\nabla g|^2]/2`$ by $`b M+o(1)`$.

In real inner products,

```math
\langle\psi,\chi[B,D]\psi\rangle
 =2\langle\chi D\psi,B\psi\rangle+
 \langle[B,\chi]\psi,D\psi\rangle+\langle[D,\chi]\psi,B\psi\rangle .
```

The first term equals $`\mathbb E\chi|\nabla g|^2`$ up to $`\mathbb E g\nabla\chi\cdot\nabla g`$, negligible by the unweighted bounds. The last term is the Dirichlet pairing of $`-\nabla f\cdot\nabla\chi`$ with $`g`$. The gradient of the first factor is uniformly small by Section 3, since $`\|\nabla f\|\le C`$ and the Hessian of $`f`$ has operator norm $`O(n^{-1/2})`$. No bound on the norm of $`B\psi`$ is needed.

For the middle error the principal coefficients of $`B`$ are block diagonal with operator norm $`O(n^{-1/2})`$, Hilbert–Schmidt norm $`O(1)`$, and the first-order coefficient vector is bounded in Euclidean norm by the explicit complex formula of Section 2. The remaining multiplication commutes. Thus

```math
\|[B,\chi]\psi\|_2\le C\left(\|\nabla^2\chi\|_{\infty,{\rm HS}}+
 \|\nabla\chi\|_\infty(1+n^{-1/2}\|\nabla\psi\|_2)\right)=o(1).
```

After averaging, all errors vanish. On the left apply Section 2. Integrating the directional kinetic term by parts gives $`O(\lambda)`$ plus $`O(n^{-1}\|\nabla\chi\|_\infty\|\nabla\psi\|_2)`$ with the leading bound independent of the cutoff. The potential error is controlled in absolute mean. This proves the localized third-moment bound. Cauchy–Schwarz gives the second claimed inequality.

Here is the uniform version needed for the order of limits. At each fixed coupling and choice of packets take **any** weak subsequential volume limit of the joint packet variables, which are tight by Section 3. In what follows $`a,b`$ denote continuum ball averages (the limits by Riemann sums), and $`M,\mathbb E`$ refer to this limiting law. Then
$
 a^2 M^2\le\mathbb E(\chi S_i)\sqrt{a M (b M + r(\lambda))},\qquad r(\lambda)\to0.
$
Indeed apply weighted Cauchy–Schwarz to the first identity before taking the limit. In the second inequality use the bound $`b M+r(\lambda)`$ on the limiting upper third moment. All terms involving cutoff derivatives disappear in the volume limit at each fixed width. The remaining directional and potential errors are bounded by a common $`r`$ on any fixed compact set of frequencies, since the cutoff is at most one. This bound does not involve the size of any packet or the cutoff support. The test functions $`\chi,\chi S_i`$ are bounded continuous, so no moment convergence of the packet variables is required.

## 5. Products and the hull

Fix $`k=\sum_{i=1}^m k_i`$ with each $`k_i\ne0`$, and $`c_i=e_{k_i}/w_{k_i}`$. Fix $`0<\zeta<\min c_i`$. Choose packets centered at the $`k_i`$. For all sufficiently small packet radii and couplings, with their upper thresholds chosen independently, we have for every packet
$
 {a^{3/2}\over\sqrt{b+8m r(\lambda)}}>c_i-\zeta/4
$
by continuity and positivity at the center. Hence under **every** such volume limit the probability of $`S_i\le c_i-\zeta/2`$ is at most $`1/(8m)`$. Otherwise choose a smooth compact cutoff supported where $`S_i<c_i-\zeta/4`$ with mass at least $`1/(8m)`$ by truncation. The preceding display and Section 4 then force the cutoff-weighted mean to exceed the support bound.

Now choose a smooth $`0\le\chi\le1`$ vanishing unless all $`S_i>c_i-\zeta`$ for noncontrol packets, and equal to one when all these $`S_i\ge c_i-\zeta/2`$ and all variables are below a large bound. Take it compactly supported. The bound can depend on the widths and coupling and can be chosen by Section 3 so that the probability of exceeding it is below $`1/8`$ under all volume limits. Thus the liminf of $`\mathbb E\chi^2`$ is at least $`3/4`$ by the union bound and tightness.

Use trial vectors $`\psi\chi\prod_i F_{q_i}`$ with independent uniform choices of frequencies in the packets. The cutoff is translation invariant. Take the sum of packet radii less than $`\delta`$. Each vector belongs to a sector with total momentum within $`\delta`$ of $`k`$. The mean squared norm is $`\mathbb E\chi^2\prod_i S_i`$ (expectation of the whole product), bounded below. By ground-state transformation the excess energy numerator is half the integrated gradient square of the multiplier. Its frequency average equals

```math
\mathbb E\left[\chi^2\sum_i a_i\prod_{j\ne i} S_j\right]+o(1)
```

at fixed coupling as volume grows. Indeed off-diagonal gradient terms contain two averaged vectors from the last display of Section 3, and cutoff derivative terms vanish there as well. All remaining packet factors are bounded on the support. The ratio of averages bounds some nonzero trial Rayleigh quotient by $`\sum_i a_i/(c_i-\zeta)+o(1)`$.

For every fixed coupling below the threshold and every $`\delta>0`$ we can now let the radii tend to zero **after** the volume limit, keeping the sum of radii less than $`\delta`$. This yields
$
 \epsilon_{\rho/\lambda,\lambda}(k,\delta)\le\sum_i {e_{k_i}\over c_i-\zeta}.
$
The threshold is independent of $`\delta`$. Take the supremum over tolerances, then the upper limit as $`\lambda\downarrow0`$, then $`\zeta\downarrow0`$, then the infimum over all finite decompositions. This gives
$
 \limsup_{\lambda\downarrow0}\epsilon_{\rho/\lambda,\lambda}(k)\le\epsilon^\rho_{\rm bg}(k).
$
Zero summands may be dropped and $`k=0`$ follows directly from the ground state. No limit at fixed coupling of an exact single momentum sector has been assumed.

## Context and sources

I build on the single-mode calculation in the proposal and [Cornean, Dereziński and Ziń](https://arxiv.org/abs/math-ph/0511007). I retain the directional kinetic term as emphasized in [#5545](https://github.com/OpenRSI-Foundation/physics-commons/issues/5545). The [simultaneous-limit result](https://arxiv.org/abs/1305.3641) uses a different ordering of limits. The new issue is reaching the hull without factorization of ground-state correlations.

[Proposal #5356](https://github.com/OpenRSI-Foundation/physics-commons/issues/5356) · [arXiv math-ph/0511007](https://arxiv.org/abs/math-ph/0511007) · [arXiv 1305.3641](https://arxiv.org/abs/1305.3641)
