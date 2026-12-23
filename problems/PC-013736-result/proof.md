# A percolation bound for quantum conditional information across sharp bubble walls

Spatial equivalence for endpoints obtained by sufficiently noisy local readout of arbitrary finitely dependent quantum states, including bounded-depth channel outputs. No compatibility of the two input preparations or of their gates at the wall is required.

The conditional mutual information between arbitrary separated sets is at most twice the log dimension of one endpoint times the probability that the conditioning sites connect the endpoints in independent site percolation on the dependence graph. This controls all three tests, even with arbitrary sites discarded. The noise flags need not be available. The endpoints admit exact bulk marginals across a zero-width cut.

## A conditional information inequality

Use any finite graph on the sites. Suppose the pre-readout state $`\sigma`$ has $`\sigma_{UV}=\sigma_U\otimes\sigma_V`$ whenever $`U,V`$ are disjoint and no graph edge joins them. On site $`x`$ apply independently a channel

```math
\Phi_x=(1-p_x)\mathcal R_{\tau_x}+p_x\Psi_x,
```

where $`\mathcal R`$ discards and prepares a fixed density matrix, and $`\Psi_x`$ is any channel. Neither the input state nor the channels need be classical. Let $`\rho`$ be the output. For disjoint sets $`A,B,C`$ with any remaining sites ignored,

```math
I(A:C\mid B)_\rho
 \le 2\log\dim A\ \mathbb P(C\leftrightarrow A\text{ through open sites in }B).
```

Here internal vertices must lie in $`B`$ and are open independently with probabilities $`p_x`$. A direct edge always connects. The bound can also use the other endpoint dimension.

To prove it, for a single site $`x`$ put $`X`$ for its unprocessed system and $`X'`$ for the output. With arbitrary quantum side information $`D`$,

```math
I(A:X'\mid D)\le p_x I(A:X\mid D).
```

Indeed, keeping the independent branch flag can only increase the left side by the chain rule. The flag alone has zero conditional information, and conditional on it the replacement term vanishes while the other is bounded by data processing. With $`B_0=B\setminus\{x\}`$, the two chain rules now imply

```math
\begin{aligned}
 I(A:C\mid B_0X')&=I(A:C\mid B_0)+I(A:X'\mid B_0 C)-I(A:X'\mid B_0)\\
 &\le(1-p_x)I(A:C\mid B_0)+p_x I(A:CX\mid B_0).
\end{aligned}
```

On the right $`x`$ is traced out in the first term and adjoined to $`C`$ **before its channel** in the second. Other site channels commute with this manipulation.

## Exploration

Start with the original $`C`$ and examine any remaining conditioning site adjacent to the current $`C`$. Expand by the inequality and interpret the coefficients as probabilities. On success enlarge $`C`$ and on failure discard that site permanently. Stop with the bound $`2\log\dim A`$ when $`C`$ touches $`A`$. If no neighbor remains and $`A`$ has not been reached, the current $`C`$ is product with the union of $`A`$ and the remaining conditioning systems by finite dependence and local processing. The conditional information then vanishes. This finite recursion is exactly exploration of the open cluster up to hitting $`A`$. It works with adaptive choice of examination order because each unused site retains its own channel. Explicitly revealing the flags of all of $`B`$ at the outset would not follow from data processing on a conditioned register.

## Spatial construction

Take a graph with edges between sites within lattice distance $`r`$, maximum degree $`\Delta`$, and $`p_x\le p`$ with $`\Delta p<1`$. A path spanning distance $`s`$ uses at least $`\lceil s/r\rceil-1`$ internal vertices. Counting simple paths from $`A`$ bounds the probability by

```math
|A|\Delta\,(\Delta p)^{\max(0,\lceil s/r\rceil-1)}/(1-\Delta p).
```

For bounded site dimension this is the required exponential estimate with polynomial prefactor, even when the opposite region is the whole exterior. The same reasoning works with any uniform exponentially subcritical connectivity estimate. Finite-depth local circuits of channels from product inputs with independent ancillary systems have the input property at twice their backward cone radius by disjointness of cones.

For the two endpoints take the larger dependence radius and use the common degree condition above. For a disk $`U`$ put the reduced state of the first endpoint on $`U`$ in tensor product with the reduced state of the second on its complement. This equals the product of the two input marginals followed by the corresponding site readouts. The product of marginals has the same finite dependence, so the theorem applies even to partitions traversing the cut and even after further arbitrary partial trace. P0 and M1 are instances of the estimate, and M0 takes empty conditioning. The interior and exterior marginals are exact. The construction also runs with the endpoints reversed.

The class contains paths under the problem's hypotheses: reduce all $`p_x`$ continuously to zero, vary the product states and then reverse the reduction for the other endpoint. The proof of spatial equivalence needs only the endpoint representation. In particular the sufficient condition refers to the channel, not to some classical flag retained in the physical state.

## Context and sources

The spatial question and tests are those of [Topological Mixed States](https://arxiv.org/abs/2506.04221). I give a sufficient endpoint condition via one-site channel contraction and an adaptive exploration. I use no assertion that a general finite Markov length is preserved by discarding a conditioning subsystem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13736) · [arXiv 2506.04221](https://arxiv.org/abs/2506.04221)
