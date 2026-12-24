# A noncrossing response bound on three aging exponents in mixed spherical descent

Necessary exponent constraints for every mixture in the question, conditional only on the stated leading powers in physical zero-temperature DMFT. No aging ansatz.

If the initial overlap has a positive limit or decays with exponent below $`3/2`$, then $`\min(1,2(1+\alpha_E)/5)\le\alpha_\mu\le1`$, with the multiplier tending to the marginal edge from below. Always $`\alpha_E\le 1+2\alpha_C`$. There is a sharper amplitude restriction at $`\alpha_\mu=1`$.

## Setup

Let $`f(q)=[\lambda q^p+(1-\lambda)q^s]/2`$, $`a=f''(1)`$, $`b=2\sqrt a`$. Work at $`p=2,3`$, integer $`s>p`$, $`0<\lambda<1`$, in the physical large-system limit before the long-time limit. Use the sign convention $`\dot\sigma=-\nabla H-\mu\sigma`$. The ingredients below are valid across this entire domain. Write $`\alpha=\alpha_E,\ \beta=\alpha_\mu,\ \gamma=\alpha_C`$, all positive.

For clarity, the random-start response for $`t>u`$ satisfies

```math
(\partial_t+\mu(t))R(t,u)=\int_u^t f''(C(t,v))R(t,v)R(v,u)\,dv,\qquad R(u^+,u)=1.
```

For $`C(t,u)`$ replace the lower integration limit by zero, the last response by $`C(v,u)`$, and add $`\int_0^u f'(C(t,v))R(u,v)dv`$. Start with $`C(u,u)=1`$. By variation of constants both functions remain positive on finite intervals: up to a first zero the kernels are nonnegative and the homogeneous term is strictly positive. This first-zero argument works on any compact time triangle. Comparison for the same linear Volterra equation yields $`C(t,u)\ge R(t,u)`$, with equality for $`u=0`$. In particular $`0<R\le1`$. Here and below $`|C|\le1`$ follows from spherical normalization.

The other input, for $`v\ge u`$, is

```math
2(1-C(v,u))\le (v-u)(E(u)-E(v)).
```

Indeed trajectory speed squared per spin is minus the derivative of the energy per spin by tangential projection. Integrate velocity and apply Cauchy–Schwarz, then take the fixed-time thermodynamic limit. This also controls $`|C(v,0)-C(u,0)|^2`$ by the same right side. With $`v=2u`$ it gives $`\alpha\le1+2\gamma`$, including a nonzero overlap limit. No differentiation of an asymptotic equivalent is needed.

## Positive expansion and an upper comparison

Set $`G(t,u)=R(t,u)\exp(\int_u^t\mu)`$. The response equation for $`G`$ loses the multiplier. Integrating it once and iterating gives a sum over $`2n`$ ordered times in $`[u,t]`$ and all noncrossing perfect matchings of them. Each arc $`(y,x)`$ contributes $`f''(C(y,x))`$. Indeed pairing the latest point with its partner leaves two independent subintervals. For length $`h=t-u`$ the majorant is

```math
B(h)=\sum_{n\ge0}\mathrm{Cat}_n a^n h^{2n}/(2n)!
=\frac{I_1(bh)}{\sqrt a h}\asymp e^{bh}(1+h)^{-3/2},
```

where $`\mathrm{Cat}_n=\binom{2n}n/(n+1)`$. This convergent majorant justifies iteration (or verify the series and use Volterra uniqueness). The asymptotic also follows by integrating $`e^{hx}`$ against the semicircle density on $`[-b,b]`$.

Hence

```math
C(t,0)\le {\rm const}\,(1+t)^{-3/2}\exp\left(\int_0^t(b-\mu(v))\,dv\right).
```

A limit $`\mu_\infty>b`$ contradicts a power tail or persistent memory. At $`\mu_\infty=b`$, a positive memory limit or $`\gamma<3/2`$ forces approach from below and $`\beta\le1`$. If $`\beta=1`$ and $`b-\mu(t)\sim A/t`$, then $`A\ge3/2-\gamma`$ for zero limiting overlap and $`A\ge3/2`$ for positive limiting overlap. This follows by dividing logarithms by $`\log t`$.

## Lower comparison from a marked arc

Take $`h=T^\delta`$ with $`0<\delta<1`$. Partition $`[T,2T]`$ into disjoint full intervals of length $`h`$ and a remainder. By monotonicity and the energy tail, one full interval $`[u,u+h]`$ has energy loss at most $`K h T^{-1-\alpha}`$. For every subinterval of length $`\ell`$ therein,

```math
0\le1-f''(C)/a\le K' \ell h T^{-1-\alpha},
```

by the speed estimate and bounded $`f'''`$ on $`[0,1]`$. The constants may depend on the mixture. Using $`1-\prod w_i\le\sum(1-w_i)`$ for factors in $`[0,1]`$, we only need the expected **sum of arc lengths** under the constant-kernel expansion.

Conditional on $`n`$ the matching is uniform and the times are uniform order statistics independent of it. The expected number of arcs containing exactly $`k`$ other pairs is

```math
\frac{(2(n-k-1)+1)\mathrm{Cat}_{n-k-1}\mathrm{Cat}_k}{\mathrm{Cat}_n},\qquad 0\le k<n .
```

Delete the marked arc and its interior and reinsert them in any gap. The mean length of such an arc is $`(2k+1)h/(2n+1)`$. Using $`\mathrm{Cat}_j\asymp4^j/(j+1)^{3/2}`$ the resulting expected sum is at most

```math
K h\sqrt{n+1}\sum_{k=0}^{n-1}[(n-k)(k+1)]^{-1/2}\le K' h\sqrt{n+1}.
```

The last sum is bounded by splitting at the midpoint. Under the normalized series $`B`$ the mean $`n`$ is $`hB'(h)/(2B(h))\le bh/2`$ by the semicircle representation. Jensen gives a mean total length $`O(h^{3/2})`$ for $`h\ge1`$. Therefore

```math
G(u+h,u)\ge B(h)\left[1-O(h^{5/2}T^{-1-\alpha})\right].
```


Choose any $`\delta<\min(1,2(1+\alpha)/5)`$. The bracket tends to one. Since $`R\le1`$, the integral of $`b-\mu`$ on this interval cannot exceed $`(3/2)\log h+O(1)`$. This excludes $`\mu_\infty<b`$, proving marginality. For approach from below with $`\beta<\delta`$ the integral would instead grow at least as a positive constant times $`T^{\delta-\beta}`$, also impossible. Let $`\delta`$ increase to the stated endpoint. This proves the lower bound whenever the approach is from below, and together with the upper comparison proves the announced constraints. For instance if $`\gamma<3/2`$ and $`\beta<1`$ then $`\alpha\le5\beta/2-1`$.

## Check

The finite test enumerates noncrossing diagrams independently, checks the full marked-arc distribution, and for a nonconstant kernel compares the actual product loss to the single-arc bound. It does not extrapolate time-series fits.

## Context and sources

The starting equations and fitted exponents are from the weak ergodicity breaking study. The aging phase diagram concerns asymptotic energies. I use the noncrossing response expansion familiar from spherical dynamics, marking one arc on a low-dissipation interval to control the relaxation exponent. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5440) · [arXiv 2303.00026](https://arxiv.org/abs/2303.00026) · [arXiv 2608.20623](https://arxiv.org/abs/2608.20623) · [arXiv math/0609546](https://arxiv.org/abs/math/0609546)
