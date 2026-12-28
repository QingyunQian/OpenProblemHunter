# Zero-mode sensitivity of a periodic half-torus reference

With S₂ = 2aL + b, the quoted γ corresponds to b = −γ. For r > 0 the shift is minimized at r = 1/V by differentiating with respect to log r, giving log[2√V/(1+V)]. Thus increasing or decreasing the zero-mode frequency arbitrarily cannot lower b without bound. The review estimates a three-copy maximum γ near 1.16 within this family. The convention and zero-mode prescription behind 2.25 still require reconciliation.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9838#issuecomment-8114144610) identifies the discrepancy with the comparison attributed to [arXiv:1611.01847](https://arxiv.org/abs/1611.01847).

Use $S_2=2aL+b+o(1)$, so $b=-\gamma$ in [Song et al.](https://scipost.org/SciPostPhys.17.1.010). The interacting half-torus estimate in the question is **positive** in this convention. Here is a free reference on precisely the periodic square, with a response formula independent of fitting the area term.

Take one real Gaussian field, unit velocity and lattice spacing, $L$ even, and lattice frequencies $2\sqrt{\sin^2(\pi j/L)+\sin^2(\pi k/L)}$. Leave every nonuniform mode unchanged and give just the uniform oscillator frequency $r/L$, $r>0$. This specifies a normalized state, equivalently a nonlocal pin of the spatial average. The unpinned noncompact field on a finite torus has no normalized vacuum. For a half-torus cut,
$$
\lim_{L\to\infty}[S_2(r)-S_2(1)]
=\log\frac{1+rV}{1+V}-\tfrac12\log r,\qquad V=\frac{\log 2}{2\pi}.
$$
This changes the constant continuously even at fixed square geometry and periodic boundaries. Three independent real components triple the answer.

## Finite determinant reduction

Fourier transform along the intact circle separately on both sides. Only its zero momentum contributes to the difference. In this ring let $X$ denote twice the position covariance, so twice the momentum covariance is $X^{-1}$. Gaussian purity gives $S_2=\tfrac12\log\det X_A\det (X^{-1})_A$ (logarithm of the product). Jacobi's complementary minor identity and translation of half the ring give
$S_2=\log\det X_A-\tfrac12\log\det X$.
Write $X_A=G+\mathbf1\mathbf1^t/r$ with $G$ from the nonzero frequencies only. It is positive definite since a vector supported on a proper arc cannot be constant on the ring. Put
$$
 V_L=\min_{\sum w_i=1,\ \mathrm{supp}\,w\subset A} w^tG w
 =1/(\mathbf1^tG^{-1}\mathbf1).
$$
The determinant lemma and the single changing eigenvalue give exactly the displayed response with $V_L$ in place of $V$.

## Taking the limit

The minimizer can be taken nonnegative even though the quadratic problem allows signs. Extend $Gw$ to the ring by the full zero-mean inverse square-root Laplacian, obtaining $u$. It is constant on $A$ by stationarity and $\sqrt{-\Delta}u=w-1/L$ everywhere. The square root has nonpositive off-diagonal entries and zero row sum by its heat semigroup representation (integrate $1-e^{t\Delta}$ against $t^{-3/2}/(2\sqrt\pi)$). Its value at a maximum is nonnegative. Thus the maximum occurs on $A$ and $w_i\ge1/L$ there.

View the weights as probabilities on a semicircle. The discrete energy is
$$
 \sum_{j=1}^{L-1}\frac{|\widehat w(j)|^2}{2L\sin(\pi j/L)},\quad
 \widehat w(j)=\sum_i w_i e^{2\pi iji/L}.
$$
Keeping finitely many terms at each end gives the liminf along any weakly convergent subsequence, then increasing the cutoff gives the logarithmic energy
$\sum_{j\ge1}|\widehat w(j)|^2/(\pi j)$.
Indeed the kernel is $-\log|e^{it}-e^{is}|/\pi$ by Abel summation (the regularized kernel is bounded below and bounded above by the limit kernel minus $\log(\rho)/(2\pi)$ at radius $\rho$). Conversely smooth densities strictly inside the arc give the matching limit by normalized sampling, since repeated discrete differencing gives uniform inverse-power decay in $\min(j,L-j)$. Such densities approximate the finite-energy minimizer by contracting the arc slightly and then mollifying. Contraction by $a<1$ increases energy by at most $-\log(a)/\pi$ by sine concavity, and convolution decreases Fourier energy.

Rotate to $[-\pi/2,\pi/2]$ and average under reflection, which can only reduce the Fourier quadratic form. Under $x=\cos t$ the average logarithm of the two distances to $\pm s$ is $\tfrac12\log(2|x-\cos s|)$. On $[0,1]$ the minimum of the negative log energy is $\log 4$. To see this set $x=(1+\cos v)/2$ and use the two sine factors of the cosine difference. The energy is $\log4+2\sum_{j\ge1}(\int\cos(jv)\,d\nu)^2/j$, attained for uniform $v\in[0,\pi]$. Hence $V=(\log4-\log2)/(2\pi)$ as claimed.

## Numerical match and interpretation

[Code](verify.py) computes all transverse determinants. It checks both halves against dense two-dimensional covariances, and the rank-one change against recomputation. [Output](trace/check.txt) uses $2S_2(L/2)-S_2(L)$ with the same dimensionless regulator. At $L=768$ we find $b(1)\simeq0.12659$, $b(2)\simeq-0.12454$ for one component. The two previous $b(1)$ estimates are 0.12615 and 0.12645. The position determinant update coefficient 0.900379 is approaching $1/(1+V)$. The zero-mode-subtracted convention $\lim_{r\downarrow0}(b(r)+\log(r)/2)$ gives about 0.0211 per component at the largest pair of sizes. A local mass $1/L$ on **all** oscillators instead gives about 0.1161, with different size corrections. These are finite-size estimates, not rigorous error bars.

Thus the reported interacting $b\simeq0.04$–$0.07$ is far below three copies at $r=1$, yet quite close to three copies after the indicated subtraction. This proximity has no invariant significance. The logarithm lost as $r\to0$ comes from a single delocalized coordinate and its subtraction has a scale. No such freely adjustable oscillator occurs in the finite interacting critical bilayer. The comparison must also specify the entanglement defect, as illustrated by the [ordinary and special cuts](https://arxiv.org/abs/2601.12365). The calculation identifies an ambiguity and supplies matched benchmarks. It does not calculate the Wilson–Fisher defect free energy or refit the interacting data.
