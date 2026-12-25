# An exact square-root time lower bound for star routing with arbitrary measurable controls

The register swap in the question for every even $`N\ge2`$, without a minimum time step, variation bound, or smoothness requirement.

I obtain $`T\ge(7\log 2/32)\sqrt N`$ at the stated error. In the normalized Choi state the entropy rate is controlled by the root sum of squares of the incident strengths. The key estimate bounds the second moment of a conditional log density by two for a qubit mediator. Regularizing the entropy before differentiating handles zero Schmidt values and measurable controls.

## 1. Choi test and cut

Use natural logarithms. Pair every physical qubit with an untouched reference in a Bell state and evolve the physical halves only. Call the vector $`\Psi`$. The physical register is exactly maximally mixed for every time. Put the first half of the leaves with their references and the center reference in $`A`$. The physical center is $`c`$. The other leaves and their references form $`B`$. We track the entropy of $`\rho=\rho_{Ac}`$.

Collect in $`H_\times`$ the terms coupling $`c`$ to a leaf of $`B`$, after subtracting from each its normalized partial trace over that leaf tensored with the leaf identity. The subtracted terms act only on $`c`$. The retained terms are orthogonal in normalized Hilbert–Schmidt inner product, by tracing out a leaf present in just one term. The subtraction is an orthogonal projection onto the zero-partial-trace subspace. Thus

```math
\|H_\times\Psi\|^2=2^{-(N+1)}\operatorname{Tr}_{\rm phys} H_\times^2
 \le \sum_{j\in B_{\rm phys}}\|H_{cj}\|_{\rm op}^2\le N/2 .
```

Importantly $`H_\times`$ commutes with all of $`A`$.

## 2. A dimension-free conditional estimate

For any density matrix $`\rho`$ on $`Ac`$, let $`d=\dim c`$, $`\sigma=\rho_A\otimes I_c`$ (unnormalized) and
$`D_\epsilon=\log(\rho+\epsilon I)-\log(\sigma+\epsilon I)`$ for $`\epsilon>0`$. I claim

```math
\operatorname{Tr}\rho D_\epsilon^2\le 2d-2.
```

First $`\rho\le d\sigma`$. Pinching in a basis of $`c`$ is an average of $`d`$ phase rotations including identity, and each diagonal block is at most the sum of the diagonal blocks. Thus the support of $`\rho`$ lies in that of $`\sigma`$. Write $`r_i,s_j`$ for the respective eigenvalues and $`w_{ij}`$ for squared overlaps of the eigenbases. Expanding the square under the trace gives exactly

```math
\sum_{r_i,s_j>0} r_i w_{ij}\left[\log\frac{r_i+\epsilon}{s_j+\epsilon}\right]^2
 \le\sum_{r_i,s_j>0} r_i w_{ij}\left(\frac{r_i}{s_j}+\frac{s_j}{r_i}-2\right).
```

The logarithm in magnitude decreases under the common shift, and $`z^2\le 2\cosh z-2`$. The first sum on the right is $`\operatorname{Tr}\rho^2\sigma^+\le d`$ since $`\|\sigma^{+1/2}\rho^{1/2}\|^2\le d`$, with the inverse on the support. The second is at most $`\operatorname{Tr}\sigma=d`$ and the subtraction is exactly two. There was no commutativity assumption on the densities.

## 3. Integrating before removing the regulator

For the absolutely continuous finite-dimensional evolution, differentiate
$`S_\epsilon=-\operatorname{Tr}(\rho+\epsilon I)\log(\rho+\epsilon I)`$ almost everywhere. Terms internal to $`Ac`$ or $`B`$ give zero by the commutator or the partial trace. In the remaining commutator one can subtract $`\log(\sigma+\epsilon I)`$ since it acts only on $`A`$. Consequently

```math
|\dot S_\epsilon|
 =|\langle\Psi,[H_\times,D_\epsilon]\Psi\rangle|
 \le 2\|H_\times\Psi\|\sqrt{\operatorname{Tr}\rho D_\epsilon^2}
 \le 2\sqrt N .
```

This uniform estimate integrates on every time interval. At fixed $`N`$ send $`\epsilon`$ to zero at the endpoints. The initial entropy is zero, so $`S(\rho(T))\le2T\sqrt N`$.

The method also handles several mediators by splitting the crossing Hamiltonian into groups according to its center endpoint. For each group subtract the conditional logarithm with only that qubit omitted from the entropy side, then sum the root-sum-square bounds. No grouping in time is needed.

## 4. Approximate swap

For the target permutation, all $`N`$ leaf Bell pairs cross the cut, and the center Bell pair stays on the left. The target left state is uniform on rank $`2^N`$. The operator error bounds the vector error by $`1/16`$, hence also the reduced trace distance. The sorted eigenvalue lists have total variation at most $`1/16`$. Here is an elementary proof of that eigenvalue inequality. Write the difference of actual and target as $`P-Q`$ with $`P,Q`$ its positive and negative parts. The matrix target plus $`P`$ dominates both matrices. Its ordered eigenvalues therefore dominate both ordered lists termwise by min-max. Summing the excess over the target list costs $`\operatorname{Tr}P`$, proving the assertion.

Couple the two lists as probability distributions by first matching their common mass. If $`E`$ records a disagreement, the entropy of the target index conditioned on the actual index is at most $`H(E)+\Pr(E) N\log 2`$. In this coupling the target alphabet has only $`2^N`$ elements, yielding

```math
S(\rho(T))\ge ((15/16)N-1)\log 2\ge (7/16)N\log 2 .
```

Combining gives the announced bound.

## Additional derivation, 25 December 2026

### Recovering the conditional estimate and improving the constant

Consider a direct Cauchy bound on the entropy derivative with $`\log\rho`$ on the state. It has no dimension-independent second moment. For example let $`c`$ be pure, with $`A`$ carrying weights $`1/2,2^{-k-1},\ldots,2^{-k-1}`$ (the second weight repeated $`2^k`$ times). The second moment grows quadratically in $`k`$, whereas the conditional log difference vanishes on the support. Even centering by a scalar leaves variance $`k^2\log^2(2)/4`$. This example tests the general conditional estimate independently of any routing trajectory.

The commutator permits subtraction of **any** operator on $`A`$. To remove exactly that spectrum take the log of the marginal tensored with the identity. The resulting two densities need not commute. In the eigenbasis overlap distribution $`p_{ij}=r_i w_{ij}`$, let $`Z=\log(r_i/s_j)`$. These weights sum to one on positive pairs by the support inclusion. The two one-sided moments are
```math
 \mathbb E e^Z=\operatorname{Tr}\rho^2\sigma^+\le d,
 \qquad \mathbb E e^{-Z}\le\operatorname{Tr}\sigma=d.
```
The first uses pinching. The second needs only the trace, even when some $`r_i`$ vanish. The shifted-log variable has smaller absolute value, and its second moment gives the exact operator quadratic form by Section 2. Since $`u\mapsto\cosh\sqrt u`$ is increasing and convex by its power series, Jensen improves that section to
```math
 \operatorname{Tr}\rho D_\epsilon^2\le(\operatorname{arcosh}d)^2.
```
For two Schmidt weights $`p,1-p`$ the pure-state test gives $`p\log^2 p+(1-p)\log^2(1-p)`$ even though the densities fail to commute for generic $`p`$. The test file includes this family. At $`d=2`$ the uniform ceiling is about 1.73438. Using it before removing the regulator bounds the rate by $`\sqrt{2N}\operatorname{arcosh}2`$ and strengthens the time guarantee to
$`T\ge[7\log 2/(16\sqrt2\operatorname{arcosh}2)]\sqrt N`$.

## Context and sources

The bottleneck work arXiv:2505.16948 discusses piecewise controls and an extension under smoothness assumptions. The earlier Frobenius light-cone argument and the small incremental entangling framework motivate the choice of norm and cut. The present argument uses the exact maximally mixed system marginal throughout. I found no earlier Commons solution on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178) · [arXiv 2505.16948](https://arxiv.org/abs/2505.16948) · [arXiv 2402.07990](https://arxiv.org/abs/2402.07990) · [arXiv 1304.5931](https://arxiv.org/abs/1304.5931)
