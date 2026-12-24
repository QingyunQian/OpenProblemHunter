# Optimal adaptive diffraction masks and a strict finite-dose Bayes risk gap

An explicitly chosen weak-phase ensemble, with exact sequential optimality over phase-only masks and a quantitative gap to independent uniform random masks at every dose.

For two pixels with relative phase equally likely to be $`\pm\delta`$, optimal mean squared error after $`m`$ electrons is $`\delta^2\cos^{2m}\delta`$. Every nonadaptive schedule is strictly worse for $`m\ge2`$. The gain over random masks has an explicit exponential lower bound.

## Physical likelihood and loss

Let $`X=\pm1`$ with equal probabilities and fix $`0<\delta\le0.2`$ radian. Uniform illumination of two pixels, with object relative phase $`X\delta`$ and pre-mask relative phase $`-\theta`$, gives port $`Y=\pm1`$ in the fixed two-point Fourier plane with

```math
\Pr(Y=y|X=x)=\tfrac12[1+y(c\cos\theta+x s\sin\theta)],\quad(c,s)=(\cos\delta,\sin\delta).
```

Both pixels interact with the object. Only this incident phase is changed. At a given count history let $`r=E[X|\mathrm{history}]`$. Use posterior mean $`\delta r`$ since the remaining mean square risk is $`\delta^2(1-r^2)`$. All mask settings are available to the estimator in both comparisons.

## One-step equality determines the entire experiment

Write $`a=c\cos\theta`$, $`b=s\sin\theta`$, $`D=1-(a+rb)^2`$. Bayes' update is

```math
r_y=\frac{r+y(ar+b)}{1+y(a+rb)}.
```

For $`|r|<1`$, $`D>0`$. Total variance gives

```math
\frac{\mathbb E(1-r_Y^2)}{1-r^2}
=1-\frac{(1-r^2)b^2}{D}
=c^2+s^2\frac{(s\cos\theta-r c\sin\theta)^2}{D}.
```

At an already certain posterior no risk remains. Otherwise choose $`(\cos\theta,\sin\theta)`$ proportional to $`(rc,s)`$, which sets the square to zero. Thus every protocol contracts expected risk by at most the stated factor in the sense of a lower bound $`c^2`$ on the ratio, and feedback realizes equality at each history. Iteration proves the optimum.

Equality at dose one requires $`\theta=\pi/2`$ modulo port exchange, leading to posterior means $`\pm s`$. Their next equality settings differ even modulo $`\pi`$. Hence no predetermined sequence can achieve equality for $`m\ge2`$, including mixtures over sequences. This also shows an advantage of dependence on the first count separately from choosing a clever first mask.

## Matched random baseline

Independent uniform pixel phases give independent uniform relative angles. Since $`D\le1`$, averaging the square gives a one-step ratio at least $`c^2+s^2(s^2+r^2c^2)/2`$. At the first step the exact average is $`1-s^2/(1+s)`$, obtained by integrating $`\sin^2\theta/(1-c^2\cos^2\theta)`$ with the tangent substitution. Consequently the ratio of random to optimal risks is bounded below by

```math
\left(1+\frac{s^3}{(1+s)c^2}\right)\left(1+\frac{s^4}{2c^2}\right)^{m-1}.
```

The bound uses identical prior, count budget and diffraction sampling. It allows the baseline optimal processing of the full record. The script sums the entire adaptive outcome tree at modest dose, checks the random first step independently and prints the guaranteed gap.

## Context and sources

The TEM retrieval work motivates the geometry. I specialize binary Bayesian measurement to the available Fourier ports and derive the mask recursion, strict open-loop obstruction and random-risk certificate. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6812) · [arXiv 2408.10590](https://arxiv.org/abs/2408.10590)
