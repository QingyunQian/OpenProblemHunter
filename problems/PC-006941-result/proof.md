# A single cheap GHZ stabilizer defect gives strict separation from the fidelity ceiling

The explicit upper-bound alternative for every $`N\ge3`$, every $`d=2^n`$ and all $`2\le k<d/2`$. Two tensor-product Pauli bases suffice if correlations can be postprocessed jointly.

The witness has unique maximum one at the target, fidelity ceiling $`F_k=k/d`$, and dimensional ceiling $`M_k\le3k/d-1<F_k`$ in the requested range. The separation is achieved on actual states of fidelity exactly $`k/d`$.

## Construction

Use $`n`$ binary coordinates of the local mode label. Write $`G=d^{-1/2}\sum_x |x\rangle^{\otimes N}`$. On bit $`b`$ use the commuting generators

```math
X_b^{\otimes N},\qquad Z_{1,b}Z_{j,b}\quad(2\le j\le N),
```

with identities implicit. For each generator $`S`$ write $`P_S=(I-S)/2`$. Give the first global flip $`S_*=X_1^{\otimes N}`$ cost one and every other generator cost two. Test

```math
W=I-P_{S_*}-2\sum_{S\ne S_*}P_S .
```

For fixed party count even counting every term separately gives $`O(n)`$ settings. All terms can also be read in the two common local bases of bitwise X and bitwise Z. Each individual Pauli string meets the given pairwise mixing restriction. No projector onto a many-body superposition has to be measured.

The zero-cost subspace is one-dimensional. The comparison generators restrict all parties to equal labels, then the flips force uniform amplitudes. The cost-one state $`G'=Z_{1,1}G`$ is likewise unique since multiplying by that Pauli returns it to cost zero. Every other simultaneous eigenspace has cost at least two. Thus, writing $`P`$ for the projector onto $`\operatorname{span}(G,G')`$ and $`f=\langle G|\rho|G\rangle`$,

```math
\operatorname{Tr}W\rho\le f+\operatorname{Tr}P\rho-1\le f .
```

Any superposition of $`G,G'`$ saturates the second bound and its fidelity can be chosen arbitrarily. In particular $`\sqrt{k/d}\,G+i\sqrt{1-k/d}\,G'`$ has equal modulus amplitudes on all labels, so is locally phase equivalent to $`G`$, and gives $`F_k=k/d`$.

## Uniformity across cuts

Every normalized $`uG+vG'`$ has across every nontrivial cut the absolute Schmidt coefficients $`|u+v|/\sqrt d`$ and $`|u-v|/\sqrt d`$, each repeated $`d/2`$ times including any zeros. Each square is at most $`2/d`$. Hence a normalized vector of Schmidt rank at most $`k`$ on that cut has squared overlap at most $`2k/d`$ with every such combination. Indeed project the combination onto the first-side Schmidt support of the vector and use the sum of the largest $`k`$ eigenvalues of its reduced density. Maximization over the combination equals the projection probability on $`P`$. Applying the same argument to $`G`$ alone gives $`f\le k/d`$. Both linear bounds survive mixture even when the relevant cut changes. Substitution gives

```math
M_k\le3k/d-1,\qquad F_k-M_k\ge 1-2k/d .
```

Thus at the indicated full-rank phase rotation the witness can certify dimension exceeding $`k`$ despite the original target fidelity attaining only the threshold. Here the comparison is to the specified fixed target, without optimizing the fidelity over local corrections. If a nonnegative observable is preferred, an affine shift by the summed costs preserves every strict comparison.

## Context and sources

The optical Pauli setting and the distinction between the two ceilings come from the question and the cited works on high-dimensional entanglement. I use unequal costs of stabilizer syndromes to bound the joint weight of two particular states. No prior Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6941) · [arXiv 2608.02439](https://arxiv.org/abs/2608.02439) · [arXiv 2405.03261](https://arxiv.org/abs/2405.03261)
