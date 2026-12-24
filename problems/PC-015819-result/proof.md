# Haar saturation loses the positive branch gap with doubly exponentially high probability

A Haar pair theorem, a specified random nearest-neighbor circuit ensemble at exponential times, and the stationary limit for independent local Haar gates. Tolerance is fixed strictly between zero and one half.

With probability at least $`1-C\exp[-c(1-2\epsilon)^2 2^N]`$ the interference cost is no larger than the distinguishability cost. Both are exponentially large. The proof compares the two thresholds without assuming matching leading constants in circuit counting.

## A threshold argument

Let $`d=2^N`$. For an ordered pair $`a,b`$ of orthonormal vectors let $`F_k`$ be the largest half absolute diagonal difference over circuits of at most $`k`$ gates, and $`G_k`$ the largest half sum of absolute cross amplitudes. Maxima exist by compactness. At the rotated pair $`a_\pm=(a\pm b)/\sqrt2`$ the half diagonal difference of a gate circuit equals half the modulus of the **sum** of the two cross amplitudes in the old frame. Therefore

```math
F_k(a_+,a_-)\le G_k(a,b).
```

This comparison is pointwise for every budget.

Draw the first two columns of a Haar unitary. Both frames have the same law. As a function of the unitary, $`F_k`$ is $`\sqrt2`$-Lipschitz in Hilbert-Schmidt distance, since each fixed circuit has this bound by expanding both diagonal differences and the maximum preserves it. Standard unitary concentration therefore bounds each one-sided deviation of size $`s`$ from the mean by $`C e^{-cds^2}`$ with universal positive constants, **uniformly in the budget**.

Let $`k_*`$ be the first budget where the mean is at least $`1/2`$. It exists since a finite synthesis budget suffices to implement a reflection about the first vector. At budget $`k_*-1`$ the original $`F`$ is less than $`1-\epsilon`$ except with probability $`C e^{-cd(1/2-\epsilon)^2}`$. At budget $`k_*`$ the rotated $`F`$ is at least $`\epsilon`$ with the same exception bound. A union bound gives

```math
C_I(a,b;\epsilon)\le k_*\le C_D(a,b;1-\epsilon).
```

No continuity in gate count or independence of the two frames is required.

## Why this is saturation

For a fixed unitary the cross matrix element conditional on the first column is a linear functional of a random unit vector in its orthogonal complement. Its squared magnitude has mean at most $`1/(d-1)`$. Each modulus is Lipschitz with constant at most $`\sqrt2`$ on the unitary generating the frame. Thus its probability of reaching $`\epsilon/2`$ is exponentially small in $`d`$ for fixed tolerance and large $`N`$. For $`k`$ gates a net of size at most $`(C N^2 (Ck/\epsilon)^{32})^k`$ suffices, by choosing locations and covering the bounded real coordinate set of each two-qubit unitary to operator error $`\epsilon/(2k)`$, padding with identities. Telescoping bounds total error by $`\epsilon/2`$. A union bound with $`k=\lfloor c_\epsilon d/N\rfloor`$ for sufficiently small $`c_\epsilon>0`$ shows $`C_I>k`$ except with exponentially small probability in $`d`$. The threshold result transfers the lower bound to $`C_D`$. Conversely either pair operation can be implemented using $`O(\operatorname{poly}(N)d)`$ gates by eliminating the two columns into two basis states with two-level rotations, then undoing the eliminations around a sign or swap. A two-level rotation costs polynomially many gates by a Gray-code route and multi-controlled rotations. Hence both logarithms to base two are $`N+O(\log N)`$ with high probability.

## Dynamics and time quantifiers

Begin with a populated pair of opposite classical strings, for example the two components of GHZ. A Z suffices to distinguish them and interference needs at least $`\lceil N/2\rceil`$ gates by untouched bits. Draw a Haar two-frame independently. Compile the common unitary carrying the two initial strings to that frame by the two-column procedure, routing all gates along a chain with swaps. Pad to a fixed block time $`T_N=O(\operatorname{poly}(N)2^N)`$ one- or two-site gates, chosen at least $`2^N`$. This specifies a distribution of local circuits without needing a full Haar unitary synthesis. After the block append ordinary independent neighboring random gates. At every fixed gate time $`t\ge T_N`$ the two columns are exactly Haar by stationarity. The initial good pair has therefore lost its positive gap by $`T_N`$ with the displayed probability. Over any $`R`$ subsequent gate times the probability of even one positive gap is bounded by $`RC e^{-c(1-2\epsilon)^2d}`$ after adjusting constants. This includes exponentially many times in $`N`$ and does not assert permanence.

For a second model use independent uniform adjacent edges and Haar two-site gates from time zero. For each fixed $`N`$ this walk converges weakly to Haar. Indeed in every nontrivial irreducible unitary representation the Fourier step is the average of the projections onto the edge-invariant subspaces, a positive contraction with norm strictly below one since the edge groups generate the whole unitary group. Matrix coefficients are dense by Peter-Weyl. Failure of the two budget comparisons is contained in the closed union $`F_{k_*-1}\ge1-\epsilon`$ or rotated $`F_{k_*}\le\epsilon`$. The same concentration bound thus holds for the limiting upper probability by weak convergence. This establishes loss also in the stationary regime of an unprogrammed random walk.

## Context and sources

Taylor and McCulloch motivate the complexity test. I use standard unitary concentration (see Lemma B.1 of the Gaussian-state reference) and elementary circuit synthesis. My step is to choose a deterministic crossing budget for the mean profile and apply it to two different frames of the same random plane. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15819) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 1903.04126](https://arxiv.org/abs/1903.04126) · [arXiv quant-ph/9503016](https://arxiv.org/abs/quant-ph/9503016)
