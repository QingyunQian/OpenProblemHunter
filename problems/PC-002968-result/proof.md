# Optimal coupled truncation ranks for plane waves and the Bargmann–Fock field

Sharp growth up to multiplicative constants for each fixed derivative order and fixed expected supremum tolerance, directly from spectral measures of the kernels.

The least deterministic rank is $`\Theta(R)`$ for the random plane wave and $`\Theta(R^2\log\log R)`$ for Bargmann–Fock. The lower bound uses a small net of residual evaluation vectors to convert expected uniform accuracy into a trace obstruction. No prescribed basis is required.

## Kernel representation

The two kernels are the characteristic functions of uniform arclength on the unit circle and standard two-dimensional Gaussian measure respectively, by the angular Bessel integral and Gaussian Fourier transform. Write $`\mu`$ for that measure. The evaluation vectors are $`v_x(\xi)=\exp(i x\cdot\xi)`$ in the real Hilbert space of Hermitian-symmetric functions in $`L^2(\mu)`$. Their span is dense by Fourier uniqueness for finite measures. Thus projection onto any real subspace gives precisely the coupling in the question. Differentiation multiplies by powers of $`i\xi`$.

## A trace obstruction for an arbitrary approximating plane

Let $`P`$ have rank $`n`$, and put $`w_x=(1-P)v_x`$. A finite set of $`m\ge2`$ residuals at mutual distance at least $`b`$ has expected maximum of the corresponding centered Gaussian variables at least $`c b\sqrt{\log m}`$. Indeed compare increments to those of independent normals of variance $`b^2/2`$. For completeness, interpolate their covariance matrices linearly and take expectation of the smooth maximum $`\beta^{-1}\log\sum e^{\beta X_i}`$. Gaussian differentiation gives derivative $`\beta/4`$ times the expected sum over ordered pairs of the two softmax weights times the increase in increment variance. This is nonnegative. Send $`\beta`$ to infinity. The independent bound follows by integrating Gaussian tails, or testing at half a standard deviation times $`\sqrt{\log m}`$ and bounding the negative part by the first normal's negative part times $`2^{1-m}`$.

On any finite grid take $`b=C/\sqrt{\log R}`$ with $`C`$ sufficiently large. Since the expected residual sup is at most $`\varepsilon<1`$, a maximal separated subset has at most $`R^{1/2}`$ elements. Enlarge the approximating plane by these residuals. Every grid evaluation is now within $`b`$ of the enlarged plane. If the $`M`$ grid vectors have Gram matrix at least $`\lambda I`$, the squared residual trace is at least $`\lambda(M-n-\sqrt R)`$ by projecting the synthesis map off a subspace of dimension at most $`n+\sqrt R`$. Hence

```math
n\ge M(1-b^2/\lambda)-\sqrt R.
```


For the plane wave use spacing $`\pi`$ along a diameter. The projected frequency has density $`1/(\pi\sqrt{1-s^2})`$ on $`(-1,1)`$, bounded below by $`1/\pi`$. Integrating exponentials over that interval gives $`\lambda=2/\pi`$ and $`M\asymp R`$.

For the Gaussian use a square grid of spacing $`h`$ in an inscribed square of side $`R`$. Restrict frequencies to $`[-\pi/h,\pi/h]^2`$. Orthogonality and the minimum density give

```math
\lambda=(2\pi/h^2)\exp(-\pi^2/h^2).
```

Take $`h^2=2\pi^2/\log\log R`$. Then $`b^2/\lambda\to0`$ and $`M\asymp R^2\log\log R`$. These lower bounds already follow from the zeroth derivative.

## Matching upper bounds

For bandwidth $`B\ge1`$ take the span of $`(i\xi)^\alpha`$ restricted by the indicator of $`|\xi|\le B`$, up to total degree $`D+k+1`$, $`D=\lceil 8e RB\rceil`$. Its dimension is $`O((RB)^2)`$, reduced to $`O(R)`$ on the unit circle with $`B=1`$ by $`\xi_2^2=1-\xi_1^2`$. Taylor expansion on the real phase gives uniform residual norm for each derivative through $`k+1`$ at most

```math
\sigma=B^{k+1}(RB)^{D+1}/(D+1)!+
\left(\int_{|\xi|>B}|\xi|^{2k+2}\,d\mu\right)^{1/2}.
```

This bounds the orthogonal projection error by an explicit polynomial competitor. In the Gaussian case choose $`B^2=12\log\log R`$. Radial integration bounds the second term by $`C_k B^{k+1}e^{-B^2/4}`$. In both cases $`\sigma\sqrt{\log R}\to0`$.

Indeed for derivatives up to order $`k`$ their residual Gaussian metrics are bounded by $`2\sigma\min(1,|x-y|)`$ using the next derivatives. A unit net followed by dyadic refinements has $`O(R^2 4^j)`$ points at level $`j`$ with parent distance $`O(2^{-j})`$. The Gaussian union bound integrated over the tail gives expected maximum absolute increment $`O(\sigma 2^{-j}\sqrt{\log(2R)+j})`$ including the base level. Sum over levels and the fixed number of derivatives, using smooth sample continuity. This gives the required tolerance for all sufficiently large radii.

## Context and sources

The Gaussian fields survey motivates comparing approximations. I found no earlier Commons solution. I use the classical Sudakov–Fernique comparison, with the required packing implication explained in the proof. The grid and spectral truncation arguments give matching rates.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2968) · [arXiv 2207.13448](https://arxiv.org/abs/2207.13448)
