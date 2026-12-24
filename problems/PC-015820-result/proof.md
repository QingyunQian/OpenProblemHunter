# Zero and extensive residual entropy on the same local quench, with an obstruction for heavy branches

Partial result under the stated pairwise gate criterion: one hand-designed, non-translation-invariant circuit built only from CNOT and SWAP gates (with minimum residual solved through a linear-growth window at every tick and all cuts), together with a general lower bound for heavy branches of any decomposition of a flat-spectrum state. This does not settle how residual entanglement scales in generic or chaotic many-body dynamics.

In a chain of size proportional to $`m`$ the entropy across a fixed cut grows to $`m\log2`$ in a window of $`2m`$ ticks. The minimum good residual is zero throughout. Another good decomposition leaves all but at most one bit. Every branch with weight bounded away from zero must itself retain extensive entropy when the unbranched entropy is extensive.

## An exactly solvable quench

Use cells from $`-10m`$ to $`10m`$ with a right and a left rail, each carrying an activity bit and a data qubit. Initially activate right movers at $`-2i`$, $`0\le i<m`$, with data $`|+\rangle`$, and left movers at $`2j`$, $`1\le j\le4m`$, with data zero. Everything else is zero. The initial state is a product. Every tick move the rails by one site in their indicated directions, then at each site $`x`$ with static bit $`c_x=1`$ add the right data into the left modulo two if both are active. These are reversible local gates. For the motion, first swap rails at each cell, then swap the left register at $`x`$ with the right at $`x+1`$. Boundary reflections do not affect any active path through tick $`7m`$. This is fixed-period unitary dynamics without measurements.

A given pair crosses at tick $`j+i`$ at site $`j-i`$. Thus in computational data coordinates the exact state at tick $`t`$ (ignoring fixed registers and following their permutations) is

```math
2^{-m/2}\sum_{u\in\mathbb F_2^m}|u\rangle |A_t u\rangle,\qquad
 (A_t)_{ji}=c_{j-i}\mathbf1_{j+i\le t}.
```

All additions are complete by $`5m`$, giving a Toeplitz matrix $`A`$.

Choose the static bits so that every nonzero $`u`$ has $`|Au|_{\rm Ham}>m/2`$. In fact independent fair choices work with exponentially high probability. For fixed nonzero $`u`$ take the smallest nonzero index $`i_0`$. As $`j`$ increases, each row uses a new fair bit $`c_{j-i_0}`$, with all other bits in that sum at smaller indices. Thus $`Au`$ is uniform. The union bound is at most

```math
2^{m-4m(1-H_2(1/8))},
```

where $`H_2`$ is binary entropy in bits. This tends to zero exponentially. One can fix the first successful bit pattern in lexicographic order. No random gates are required during evolution.

## Spatial cuts and full time dependence

For any spatial cut, call the right-moving message indices on its two sides $`I,J`$ and the left-moving output indices on those sides $`P,Q`$, respectively. By adding within-side contributions back locally on each side the state becomes the tensor product of two uniform linear graphs across the cut. The Schmidt probabilities are flat and the entropy in bits is exactly

```math
r=\operatorname{rank}_{2}(A_t)_{Q,I}+\operatorname{rank}_{2}(A_t)_{P,J}.
```

Indeed the preimages of each image word have equal cardinality and give orthogonal uniform states. The two ranks here mean ranks of the indicated submatrices. In particular for the cut just after site $`5m`$, during $`5m\le t\le7m`$, every output is to the left, and

```math
r=\#\{i:t-2i>5m\}=\lceil(t-5m)/2\rceil .
```

This uses full column rank. Before this window no message has crossed that cut. Inactive blank outputs farther right before assembly carry no information. The growth window and the saturated entropy are both proportional to chain length.

## The same state has very different good decompositions

Throughout this window resolve all messages. Each of the $`2^m`$ branches is a product word of weight $`2^{-m}`$. Any two are distinguishable with one Z. Fewer than $`m/4`$ arbitrary one- or two-qubit gates leave at least one differing output bit untouched, so both transition elements vanish. The pairwise gap grows linearly for every fixed tolerance in the question. Thus **all cuts simultaneously** have zero weighted residual, necessarily minimal. The same branch labels persist throughout the window.

Instead resolve only the first $`k`$ message bits with $`1\le k\le m`$, keeping a normalized coherent sum within each group. The weights are $`2^{-k}`$ and distinguishability still costs one gate. Every cross-group pair of words has more than $`m/2`$ differing output bits, so the transition elements vanish term by term for the same circuit-size range. In the rank formula delete the fixed message columns (fixed contributions on the outputs are local translations). Each branch and the weighted residual at the displayed cut now have exactly $`(r-k)_+`$ bits. In particular the two weight-half branches for $`k=1`$ retain all but one bit once growth starts.

## An obstruction independent of the choice of branches

For a flat Schmidt spectrum of rank $`D`$ across any cut, let a normalized branch have squared overlap $`p`$ with the full vector, exactly its weight in any orthogonal decomposition. If its entropy in nats is $`S`$, then for $`1<K<D`$ integer,

```math
S\ \ge\ \log K\,(\sqrt p-\sqrt{K/D})_+^2 .
```

Indeed project on its first $`K`$ Schmidt vectors on the first side. The full state has projection probability at most $`K/D`$. The branch's remaining Schmidt probabilities are each at most $`1/K`$, so their total is at most $`S/\log K`$. Bound the two overlap terms by Cauchy-Schwarz. This argument extends to arbitrary spectra by replacing $`K/D`$ with the sum of the first $`K`$ full-state probabilities.

With $`K=\lfloor D/(\log D)^2\rfloor`$ at large $`D`$, every branch has $`S\ge p\log D-O(\log\log D+1)`$ uniformly. Thus the residual is at least $`(\sum p_i^2)\log D-O(\log\log D+1)`$. In particular constant-weight branches cannot give uniformly low entanglement. If all are products, even the rank-one overlap bound already requires at least $`D`$ branches. The low-residual description above therefore has a genuine multiplicity cost.

## Context and sources

The gate tests are those of Taylor and McCulloch. The example addresses how much spatial entanglement can remain, as distinct from just finding decohered sectors. I use a moving register circuit with static binary couplings, and derive the rank and branch-weight formulas below. I found no prior Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15820) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2308.04291](https://arxiv.org/abs/2308.04291)
