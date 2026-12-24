# Fractional moments at the tail pole

This answers the explicit-scaling-hypotheses version. It does not establish those hypotheses for a particular microscopic Hamiltonian. In comparison with the independent-generations cascade of Monthus and Garel, the following test uses a single scale split at a time. No independent recursion in scale, independence across boxes, or analytic continuation in replica number is used.

Write $`T(L)=\exp E\log P_q(L)`, $`t=\tau_q^{\rm typ}`, $`x=x_q>0`. For the limiting variable $`Y` the stated positive density asymptote implies $`M(s)=E Y^s<\infty` for $`0<s<x` and $`(x-s)M(s)\to c>0` by integration. Only divergence of $`M(s)` at this endpoint is needed below.

## Sufficient scaling hypotheses

Along an unbounded sequence of integers $`b`, divide the sample of side $`b\ell` into $`b^d` boxes. Let $`W_i` be their masses and $`Y_i` the internal $`q`-participation ratios of their separately normalized intensities, divided by $`T(\ell)`. Assume masses and intensities positive whenever needed for negative powers.

1. For each fixed $`b`, $`T(b\ell)/T(\ell)\to b^{-t}`, and these box variables have a joint limiting law as $`\ell\to\infty`, with the weighted contributions converging jointly to $`Z_i=W_i^qY_i`. In what follows the symbols are for that limit. Assume the usual coarse-box exponent matching at order $`qx`,

```math
A_b=E\sum_i W_i^{qx}=b^{-\tau_{qx}+o(1)} .
```

This concerns the normalized **masses** only. It is a separate hypothesis about matching the box and site definitions.

2. Internal tail transfer. For some $`K_b\ge1` with $`\log K_b=o(\log b)`, and $`s<x` sufficiently close to $`x` at each fixed $`b`,

```math
K_b^{-1} M(s)\le E[Y_i^s\mid W_i]\le K_b M(s)
```

almost surely for every contributing box. For instance a uniform two-sided comparison of conditional upper tails with the limiting upper tail beyond a $`b`-dependent cutoff suffices after increasing $`K_b` by a constant factor. Allow $`E\sum W_i^{qs}\to A_b` as $`s\uparrow x` (automatic for positive masses by domination with $`1+W_i^{qx}`).

3. Sparse joint extremes. Color the boxes with $`m_b=b^{o(1)}` colors so that distinct boxes of the same color have the following integrable products. For $`0<x\le1` require $`E(Z_i Z_j)^{x/2}<\infty`. For $`x>1` require $`E[Z_i^{x-1} Z_j]<\infty` in both orders. There is **no uniform bound** on these finite moments as $`b` grows. Bad pairs may form any graph of subpower maximum degree by greedy coloring. Within such clusters even identical copies are allowed.

These are sufficient tests on different observables. In particular the second condition does not compare the tail of a sum to the sum of tails. It can be weakened to the same bounds on $`\sum_i E Z_i^s/M(s)` relative to $`\sum_i E W_i^{qs}`.

## Proof

At finite size $`P_q(b\ell)=T(\ell)\sum_i W_i^qY_i` exactly. First take $`\ell\to\infty` **in law** to obtain $`Y\stackrel{d}{=}b^t\sum_i Z_i`. No passage of a large moment through this limit is involved.

Let $`U_a` be the sum for color $`a`. For fixed $`b`,

```math
\sum_a E U_a^s=\sum_i E Z_i^s+O_b(1),\qquad s\uparrow x.
```

For $`s\le1` the deficit when merging two terms is bounded by their minimum to power $`s`, hence by their product to power $`s/2`. Iteration and subadditivity of the $`s/2` power give a sum over pairs, dominated using $`1+(Z_i Z_j)^{x/2}`. For $`x>1` work with $`s>1` near $`x`. In a color choose a largest summand $`z_i`. By the mean value theorem the excess above the sum of individual powers is between zero and $`s(b^d z_i)^{s-1}\sum_{j\ne i} z_j`. Sum over possible maximizers and use $`z_i^{s-1}\le1+z_i^{x-1}`. All first moments exist since the positive sum has law $`b^{-t}Y`. This proves the asserted estimate.

For nonnegative numbers the ratio between the power of their sum and the sum of their powers lies between $`\min(1,m_b^{s-1})` and $`\max(1,m_b^{s-1})` when the denominator is positive. Apply the inequalities to the color sums, take expectations, divide by $`M(s)`, and let $`s\uparrow x`. The left sum to power $`s` has expectation $`b^{-st}M(s)`. The bounded errors vanish for **each fixed** $`b`. Tail transfer squeezes the remaining diagonal contribution and gives

```math
\min(1,m_b^{x-1})K_b^{-1} A_b
\le b^{-xt}\le
\max(1,m_b^{x-1}) K_b A_b .
```

Taking logarithms and dividing by $`\log b` now proves $`x\tau_q^{\rm typ}=\tau_{qx}`. At $`x=1` the color factor is exactly one.

## Scope of the test

The displayed squeeze gives a quantitative diagnostic even with polynomially growing transfer constants or cluster sizes. The absolute exponent discrepancy is bounded by the limsup of $`(\log K_b+|x-1|\log m_b)/\log b`. The cluster dependence cannot simply be dropped from the moment estimate. A cluster of $`m` identical Pareto variables contributes $`m^x` times one pole coefficient to the sum, versus $`m` times to the diagonal. Independent clusters can still be colored with $`m` colors. This also explains why a one-point limiting density alone does not justify the diagonal step.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
