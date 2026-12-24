# Unit-factor Lieb–Thirring transfer fails on a magnetic triangle, even for positive moments

A counterexample to the universal unit multiplier. For every moment order $`0\le\gamma\le1/2000`$ and potential exponent $`p\ge32+\gamma`$ the same three-point construction works after scaling the diagonal.

A flux of pi makes the lowest level double. The nonmagnetic counting estimate is proved for every diagonal potential by reducing the optimal first-eigenvalue inequality to three stationary ratios with exact rational root brackets. A constant potential violates the transferred estimate.

## The example

Use counting measure on three points, write $`J`$ for the all-ones matrix, and let $`s=p-\gamma\ge32`$, $`a=52s/32`$. Take

```math
H_s=(a+2)I-J,\qquad M_s=aI+J .
```

Both are positive. If $`A=J-I`$, the heat operators are $`e^{-(a+1)t}e^{\pm t A}`$ with the plus for $`H_s`$. Entrywise absolute values in the exponential series give the required domination. Write $`C=151/100`$.

## Counting at the base point

I claim

```math
N_-(54I-J-V)\le \sum_{i=1}^3 (V_i)_+^{32}/(C\cdot52^{32}),
\tag{1}
```

where $`N_-`$ counts strictly negative eigenvalues. Replace $`V`$ by its positive part by monotonicity. If there are at least two strictly negative eigenvalues then some $`V_i>54`$, by restriction to the orthogonal complement of the constant vector. This suffices for two since $`(54/52)^{32}>2C`$. For three all diagonal entries must be negative, so every $`V_i>53`$ and $`(53/52)^{32}>C`$.

For a single negative eigenvalue, Hölder gives (1) if, for all nonnegative $`u\ne0`$ and $`q=32/31`$,

```math
\frac{54\sum u_i^2-(\sum u_i)^2}{(\sum u_i^{2q})^{1/q}}
 \ge 52 C^{1/32}.
```

Taking absolute values of a trial vector can only decrease its free energy. Minimize the numerator subject to $`\sum u_i^{2q}=1`$. A minimum has no zero component since increasing such a component decreases the numerator to first order and normalization changes only at higher order. Its components satisfy
$`54u_i-\lambda u_i^{2q-1}=\sum_j u_j`$ with $`\lambda>0`$ by contraction with $`u`$. The left side is strictly concave on the positive axis and takes a prescribed positive value at at most two points. Up to rescaling and permutation use $`(t^{31},1,1)`$ with $`t>0`$.

The 32nd power of the quotient divided by $`52^{32}`$ is

```math
R(t)=\frac{h(t)^{32}}{52^{32}(t^{64}+2)^{31}},
 \quad h(t)=53t^{62}-4t^{31}+104 .
```

Logarithmic differentiation shows the derivative has the sign of
$`D(t)=t^{64}-52t^{33}+53t^{31}-2`$. There are at most three positive roots by Descartes' rule. One is 1. The others lie in $`[b,b+10^{-9}]`$ for $`10^9 b=987637637,1045525453`$ respectively, by opposite endpoint signs. At 1 the ratio exceeds $`C`$. On either interval $`h`$ is increasing and

```math
h(b)^{32}>C\cdot52^{32}((b+10^{-9})^{64}+2)^{31}.
```

These are integer comparisons after clearing denominators, reproduced in the script. This exhausts the possible minimizers and proves (1).

## Transferring the base estimate to more exponents

For $`V\ge0`$ put $`W_i=52(V_i/a)^{s/32}`$. The tangent at $`V_i=a`$ gives $`W_i\ge52+V_i-a`$. Hence $`H_s-V\ge H_{32}-W`$, and

```math
N_-(H_s-V)\le \frac{\sum (V_i)_+^s}{C a^s}
```

also for real $`V`$ by the same monotonicity. For $`\gamma>0`$ integrate the bound at $`V-\tau I`$ against $`\gamma\tau^{\gamma-1}d\tau`$ over positive $`\tau`$. The additional factor is
$`\gamma\int_0^1 x^{\gamma-1}(1-x)^s dx\le s^{-\gamma}\Gamma(1+\gamma)\le s^{-\gamma}`$
by exponential comparison and log convexity of Gamma between 1 and 2. Therefore in the question one may take

```math
L=(C a^s s^\gamma)^{-1}
```

including $`\gamma=0`$ with strict counting.

## Violation

Set $`v=a(1+1/(320s))`$ and $`V=vI`$. The two lowest levels of $`M_s-V`$ are $`-a/(320s)`$, while the third is positive. The ratio of the proposed right side to the actual left side is

```math
\frac{3}{2C}\left(1+\frac{1}{320s}\right)^s (320+1/s)^\gamma
 \le\frac{150}{151}\exp(1/320+6/2000)<1.
```

Here $`321<e^6`$ and $`\log(151/150)\ge1/151`$. Thus even a nonoptimal constant certified uniformly in the potential for $`H_s`$ is too small for $`M_s`$.

## Context and sources

Frank's semigroup-domination theorem provides a transfer with a loss. This answers the unit-factor alternative in the abstract setting of the card. I found no previous Commons submission on it.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4425) · [arXiv 0903.0561](https://arxiv.org/abs/0903.0561) · [arXiv 0809.3797](https://arxiv.org/abs/0809.3797) · [arXiv 2007.09326](https://arxiv.org/abs/2007.09326)
