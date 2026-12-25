# Two local measurement settings force volume-law entanglement in any effectively collapsed ensemble

The universal conjunction (c) and (d) already fails on a bounded, autonomous nearest-neighbor spin chain, even allowing arbitrary pure-state ensembles.

Two settings of simultaneous on-site measurements suffice. At mean disagreement probability at most $`0.02`$ in each setting, the branch-average entropy across one cut must exceed $`0.802L`$ bits on $`L`$ cells. This rules out even subvolume average entanglement. The bound tolerates leakage from the encoding in individual branches.

## Operational statement

Include among feasible measurements a fixed choice of local basis at each site, parallel readout and linear-time classical processing. Take (d) to imply sublinear entropy across the middle cut of a chain. There is no prescription satisfying both (c) and (d), even at one time. The proof does not presume a rule for selecting branches, orthogonality, their number, or a tolerance on matching branch vectors.

## An autonomous preparation

Use even $`L`$ cells. Cell $`i`$ contains two consecutive spins of a moving register of length $`M=2L`$ and one stationary qubit. On the two spins encode zero and one by a single excitation in the first and second position respectively. Start in the product over cells of Bell states between the encoded qubit and its stationary partner. Only moving spins evolve, under

```math
H=\sum_{j=1}^{M-1}\frac{\sqrt{j(M-j)}}{M}
(\sigma^+_j\sigma^-_{j+1}+\sigma^-_j\sigma^+_{j+1}).
```

Every term has norm at most one half. In the one-excitation sector this is $`2J_x/M`$ for spin $`(M-1)/2`$. The symmetric tensor realization on $`M-1`$ spins gives a reversal with phase $`(-i)^{M-1}`$ at $`T=\pi M/2`$. In an ordered hard-core position basis the $`L`$-particle generator is the exterior-power **infinitesimal** action of the one-particle generator. A legal hop crosses no occupied position and collisions vanish in the exterior product. Hence evolution is the exterior power of the one-particle evolution. Reordering after reversal contributes exactly $`(-1)^{L(L-1)/2}`$ independent of the logical word. Both phases are global. Reversal exchanges the two positions in each cell, a known logical flip absorbed in the readout.

At $`T`$ there are $`L`$ disjoint Bell pairs across the middle cut. The state has a perfect local return at $`2T`$ up to a phase. One may enforce persistent local nonequilibration by adjoining a decoupled precessing spin at the left end, initially transverse to its field. The estimate below survives this addition. If an initial product of individual spins is desired, conjugate the preparation, Hamiltonian and readouts by the same product of on-site basis changes sending the starting Bell states to product vectors. The interaction range in cells stays one.

## A measurement valid outside the code

On the four-dimensional side of each pair identify the whole space with a logical qubit and a flag, the code having flag zero. Compare the two logical outcomes in the $`X`$ basis, or in the $`Z`$ basis, in both cases also testing the flag. Count a nonzero flag as failure. These are two parallel on-site settings, each returning the fraction of failed pairs. Only classical data cross the cut. Both expectations vanish exactly on the prepared state.

Suppose an ensemble of pure branches of probabilities $`p_s`$ gives mean failure rates at most $`\epsilon_X,\epsilon_Z`$ on these two bounded observables. On pair $`i`$ in branch $`s`$ let $`\delta_{si}`$ denote one minus the probability of its ideal Bell vector with flag zero. The two success projections commute because $`XX`$ and $`ZZ`$ commute. Their intersection is exactly that rank-one projection. Thus

```math
\bar\delta=L^{-1}\sum_{s,i}p_s\delta_{si}\le\epsilon_X+\epsilon_Z.
```

This union bound does not require physically performing a Bell measurement.

## Entropy witness

Orient each pair as left $`A_i`$ and right $`B_i`$ regardless of which side has the flag. Work in bits. For its reduced state average over simultaneous Pauli actions $`P\otimes P^*`$ on the logical qubits leaving the flag alone. Conditional entropy is concave by strong subadditivity and invariant under each local unitary, so this can only increase $`S(A_i|B_i)`$. The new right marginal is maximally mixed on the logical qubit and independent of any right flag. Its entropy is at least one. The target weight is unchanged. Pinching into the target and the remaining seven dimensions bounds the joint entropy from above by $`f(\delta)=h_2(\delta)+\delta\log_2 7`$. Consequently

```math
S(A_i|B_i)_s\le f(\delta_{si})-1.
```

For each pure branch the chain rule and strong subadditivity give

```math
-S(A)_s=S(A|B)_s
=\sum_i S(A_i|A_{<i}B)_s
\le\sum_i S(A_i|B_i)_s .
```

An extra left spectator costs at most one bit on the right side of this inequality. Averaging and using concavity gives, without the spectator,

```math
\sum_s p_s S(A)_s\ge L[1-f(\bar\delta)].
```

For total error at most $`0.02`$, monotonicity up to $`7/8`$ gives the stated coefficient. Even a vanishing weight of exceptional high-entropy branches cannot explain this, since the cut entropy is at most $`3L/2`$. For a target whose own failure rates are nonzero, just add them to the two approximation errors. The obstruction persists on an open neighborhood in these two measured quantities.

The cut and the measurements serve to test a proposed answer. No such information has to be passed to a branching algorithm. Failure on just these two tests precludes the conjunction of all four requirements independently of the tree and density conditions.

## Context and sources

Riedel lists the desiderata. I use the fixed-sector mirror of Albanese, Christandl, Datta and Ekert as a preparation device. The obstruction comes from a conditional entropy estimate on arbitrary branches tested with coarse sums of local measurement records.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14036) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv quant-ph/0405029](https://arxiv.org/abs/quant-ph/0405029) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494)
