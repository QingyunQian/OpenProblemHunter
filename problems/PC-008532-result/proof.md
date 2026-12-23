# Small Palassini–Young interfaces vanish in probability and every joint distributional limit is diagonal

For $`0<\epsilon<\sqrt{\pi/2}`$ I exclude a surviving interface in any deterministic subsequential distributional limit. The stronger pathwise question about exceptional volumes chosen after seeing the entire disorder remains open.

The fraction of changed bonds tends to zero in every finite $`L^p`$. The probability of a change anywhere in a fixed observation window tends to zero. The key is a componentwise bound by $`\sqrt{2/\pi}`$ on the density of the limiting empirical flexibility distribution, using the recent absence-of-criticality results.

## Finite deterministic observation

Write $`m=|E_L|`$ and $`R_L`$ for the interface size divided by $`m`$. Write $`s_e`$ for the ground bond product. The flexibility $`f_e`$ is half the least unperturbed cost to reverse $`s_e`$. Equivalently it is $`|J_e-c_e|`$, where $`c_e`$ is found by separately optimizing the two bond signs with the contribution of $`J_e`$ removed. The critical value is independent of $`J_e`$.

A change on even one edge $`e`$ requires excess energy at least $`2 f_e`$. The PY minimizer has excess at most $`2\epsilon R_L`$, since the perturbed link overlap drops by $`2R_L`$. Thus with the empirical flexibility probability law $`P_L`$,

```math
R_L\le P_L([0,\epsilon R_L]).
```

Replacing $`R_L`$ inside the interval by one would lose the argument below.

## A spatial anti-concentration lemma

Take any deterministic subsequential joint excitation limit from periodic boundary conditions. Use the ordinary stationary law of the disorder and the marked ground pair with all one-bond excitation data. The spatial flexibility distribution $`P`$ is the almost sure ergodic-theorem limit on growing cubes, averaging the three positive edge orientations. I claim

```math
P(I)\le \sqrt{2/\pi}\, |I|
```

almost surely simultaneously on intervals of the nonnegative line. No ergodicity of the joint law is assumed.

Fix a bond $`b`$. Couple the entire one-bond sweep by first sampling data independent of $`J_b`$ and then setting $`J_b=t`$. Here are details that matter for conditioning. For each $`e\ne b`$ retain the four optimized scores (negative energies) with the two bond signs fixed and the term at $`b`$ omitted, subtracting a common maximum. These relative scores are tight, since changing either of two distinct signs can be done by flipping endpoints with cost bounded by local absolute couplings (choose the unshared endpoints). Retain also the two optimized configurations with sign at $`b`$ fixed. Take a further joint subsequence with these countably many marks. Independence from the sampled $`J_b`$ of the data for this sweep is preserved. This is the finite-constraint excitation construction in Lemma 2.1 of the second reference. For each $`e\ne b`$, $`f_e(t)`$ is one half the absolute difference of the two maxima over the sign at $`b`$, each a maximum of two affine scores of slopes $`\pm1`$. Thus $`f_e`$ is continuous and 1-Lipschitz. At a regular $`t`$, its slope is zero unless the excitation reversing $`e`$ changes $`b`$, in which case the slope has magnitude one. Indeed the two optimizers then have opposite signs at $`b`$. At the sampled disorder there are no sign ties, using independence and continuity of the corresponding couplings. This joint construction also records the limiting critical boundaries by their bond products.

For almost every sweep and Lebesgue-almost every $`t`$ the set of $`e`$ whose critical boundary contains $`b`$ has zero spatial density. For this input use absence of both kinds of criticality, Theorem 4.13 of the first reference and Corollary 4.10 of the second. The outgoing boundary at $`b`$ itself has zero density and incoming incidence outside it has zero density. The statement applies under the original stationary periodic excitation law at the sampled $`J_b`$. Fubini and the strictly positive Gaussian density transfer it to the sweep. All other one-bond ties or breakpoints can be discarded on the same almost-everywhere basis.

For a bounded Lipschitz function $`g`$, the difference of the spatial box averages of $`g(f_e)`$ at any two finite sweep parameters is bounded by its Lipschitz constant times the integral between them of the fraction of active slopes, with the one exceptional bond $`b`$ counted throughout. This tends to zero by bounded convergence. Consequently the limiting spatial integral $`P(g)`$ is independent of the position on the sweep, for a countable determining family simultaneously. In particular $`P`$ and $`c_b`$ are jointly measurable up to completion in the sweep data independent of $`J_b`$. This step would fail if one conditioned on an arbitrary mark selected after seeing $`J_b`$.

Conditionally on those data the chance of $`|J_b-c_b|\in I`$ is at most twice the maximum Gaussian density times $`|I|`$. Now multiply by any nonnegative bounded function of $`P`$, use stationarity and the spatial ergodic theorem to average over $`b`$, and obtain the claimed bound, first for rational intervals and then for all intervals. The same proof gives constant $`2\|p\|_\infty`$ for other everywhere positive bounded bond densities whenever the no-criticality inputs apply.

## Return to finite boxes

One must still relate the macroscopic empirical law to spatial averages of a local limit. Here a one-sided bound suffices. For a bounded nonnegative continuous test $`g`$ and a fixed radius $`r`$, the spatial average of $`g`$ over the whole torus equals the average over origins of its radius-$`r`$ box averages $`B_r`$. Hence for $`c=\sqrt{2/\pi}\int_0^\infty g(x)dx`$ and compactly supported $`g`$,

```math
\mathbb E (P_L(g)-c)_+\le\mathbb E(B_r-c)_+.
```

First pass on the right to the joint local limit, then send $`r`$ to infinity. The lemma makes the resulting upper bound zero. This argument uses periodic translation symmetry and avoids any assertion that the finite empirical law must equal an ergodic component of the local limit.

Take any subsequence and extract joint weak limits of $`R_L,P_L`$ and local excitation marks. Tightness of $`P_L`$ follows from a single endpoint-flip bound on $`f_e`$ and the Gaussian first moment. By the last inequality on countably many tests any resulting empirical-law limit $`P_*`$ is dominated by $`\sqrt{2/\pi}\,dx`$ almost surely. Use an almost surely convergent representation for the pair of macroscopic variables. The limit is atomless so the moving endpoint in the first display passes to the limit. Thus $`R\le\sqrt{2/\pi}\epsilon R`$ and $`R=0`$. This proves convergence in probability, hence in finite moments by boundedness. The expected disagreement probability at any fixed edge is $`\mathbb E R_L`$ by symmetry, giving the fixed-window statement by a union bound. The PY minimizer is unique modulo global flip almost surely since the finite collection of affine comparisons has no ties off null hyperplanes. All joint local weak limits agree in their two bond-product coordinates, hence in ground-state pairs.

## Context and sources

I use the PY construction and no-space-filling result of [Newman and Stein](https://arxiv.org/abs/2510.27507), especially Theorems 4.13 and 6.5, and the one-bond framework and Corollary 4.10 of [arXiv:2611.31584](https://arxiv.org/abs/2611.31584). The additional argument keeps the anti-concentration estimate after conditioning on the spatial flexibility distribution, then uses the actual random interface fraction in the perturbation budget.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8532) · [arXiv 2510.27507](https://arxiv.org/abs/2510.27507) · [arXiv 2611.31584](https://arxiv.org/abs/2611.31584)
