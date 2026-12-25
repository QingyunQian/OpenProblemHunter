# An exact Hermitian Neel tower from reversible path weights with exponentially local corrections

Existence of a uniformly summable sequence of local root corrections with exact closure on the N+1 Neel tower. I give an explicit coefficient prescription in a resolved local commutator basis. This does not assert that every numerical choice of coefficients converges.

I construct a translation-invariant Hermitian single-flip deformation of PXP. At each flippable site its physical amplitude is between 1 and $`\sqrt{3/2}`$. The interaction has an exponential tail uniform in ring size. Its exact invariant tower is spin $`N/2`$ and gives perfect transfer between the two Neel states and perfect returns. The proof uses the forward and reverse probabilities of a uniformly chosen legal flip ordering.

## 1. Prescription directly on the ring

Let the initially excited sublattice be $`A`$, its complement $`B`$. Write $`n_i`$ for the excitation projector and $`P_i=1-n_i`$. A forward flip $`F_i`$ is the PXP-projected lowering of the excitation on $`A`$, or raising on $`B`$. Take $`N=2m`$.

For a permitted flip at $`i`$, look along the **same** sublattice, excluding $`i`$. Let $`r,s`$ be the first distances in sublattice steps to an unexcited site on the left and right. When all other sites of that sublattice are excited set both distances to infinity. Define

```math
z_r=\sum_{j\ge0}(2j+1)^{-2r},\quad z_\infty=1,\quad
g(r,s)=\sqrt{z_r z_s/z_{r+s}}.
```

Use the usual convention for addition of infinity. These diagonal controls do not read the bit being flipped. My generators and physical Hamiltonian are

```math
S^+=\sqrt2\sum_i g(r_i,s_i)F_i,\quad S^-=(S^+)^\dagger,\quad
S^z=[S^+,S^-]/2,\qquad H=(S^++S^-)/\sqrt2 .
```

The factor $`\sqrt2`$ fixes the spin units, so the physical all-alternating flip has amplitude one. Multiplying the Hamiltonian by $`\sqrt2`$ instead implements the convention $`H=S^++S^-`$.

## 2. A reversible ladder on ideals

Give the sites the partial order in which every $`A`$ precedes its two adjacent $`B`$ sites. The sites already flipped relative to the starting pattern form an order ideal $`I`$. This is a bijection on the whole constrained basis. Write $`e(U)`$ for the number of linear extensions of an induced poset and $`e(\varnothing)=1`$. A uniformly chosen full extension has rank-$`k`$ prefix set $`I`$ with probability

```math
\pi_k(I)=e(I)e(I^c)/e(V).
```

The order of the past and the order of the future may indeed be concatenated arbitrarily. For an allowed edge $`J=I+i`$ put

```math
p_{IJ}=e(J^c)/e(I^c),\qquad q_{JI}=e(I)/e(J).
```

These are stochastic in the forward and reverse directions respectively. They satisfy $`\pi_k(I)p_{IJ}=\pi_{k+1}(J)q_{JI}`$.

On that edge give the raising matrix element the positive value

```math
w_{IJ}=\sqrt{(N-k)(k+1)p_{IJ}q_{JI}}.
```

Define $`|k\rangle=\sum_{|I|=k}\sqrt{\pi_k(I)}|I\rangle`$. These vectors are normalized and orthogonal. The coefficient at $`J`$ after raising is $`\sqrt{(N-k)(k+1)\pi_{k+1}(J)}\sum_{I}q_{JI}`$. The lowering calculation sums $`p_{IJ}`$ instead. Thus both actions stay exactly in the span, with the standard spin entries. This proves the root relations there, including $`S^z|k\rangle=(k-N/2)|k\rangle`$, **provided** the edge formula equals the prescribed local generator. That locality is the main issue.

## 3. Evaluating the weights

Use $`v(U)=e(U)/|U|!`$. The multinomial interleaving factors cancel, so $`v`$ multiplies over disconnected components and

```math
w_{IJ}^2=\frac{v(J^c)v(I)}{v(I^c)v(J)}.
```

A proper connected alternating interval of $`l`$ sites has volume $`p_l=E_l/l!`$, where $`E_l`$ counts alternating permutations. In particular

```math
p_{2r-1}=2(2/\pi)^{2r} z_r .
```

This is Eq. (S1) of Pandey and Bar Lev. Equivalently the generating function of the odd fractions is $`\tan x`$ by splitting at the maximum, and the identity follows by expanding its paired poles.

Suppose first $`i\in A`$. Adding $`i`$ adds an isolated vertex to $`I`$ because neither neighboring $`B`$ can have been flipped before it. In $`I^c`$ both those neighbors are present. Continue each way through unflipped $`A`$ sites until the first already flipped $`A`$. The intervening $`B`$ sites are necessarily unflipped. Deletion of $`i`$ therefore splits a path of $`2r+2s-1`$ sites into paths of lengths $`2r-1,2s-1`$. This includes the possibility that the two stopping sites coincide. Consequently

```math
w_{IJ}^2=\frac{p_{2r-1}p_{2s-1}}{p_{2r+2s-1}}=2g(r,s)^2 .
```

For $`i\in B`$ reverse the order and complement the ideal, which exchanges the sublattice roles. The stopping sites are again the first **physical vacancies** on its sublattice. The same expression results.

If no stopping site exists, the full cycle must be treated separately. At the bottom all $`m`$ first moves are equiprobable and the reverse move is unique. Hence $`w^2=N/m=2`$. The top follows by reversal. This also gives the two-site case directly. This check prevents a spurious boundary weight on the perfect alternating state.

By covariance of the two decreasing functions $`j\mapsto(2j+1)^{-2}`$ and $`j\mapsto(2j+1)^{-2s}`$ under normalized weights proportional to $`(2j+1)^{-2r}`$, $`z_{r+s}/z_r`$ increases with $`r`$. Thus the maximum of $`g`$ is at $`(1,1)`$, giving $`g^2=3/2`$. Since $`z_{r+s}\le z_s`$ the lower bound is one. The amplitude rule uses no choice of sublattice origin in $`H`$, which has one-site translation and reflection symmetry.

## 4. A summable recursion and its local error basis

Here is a coefficient rule that does not require fitting spectra. Start from physical PXP. At step $`l`$ resolve each gap up to distance $`l`$ and put infinity for an unresolved gap. Stop scanning before returning to the center. Replace the preceding amplitude by the resulting value of $`g`$. The step-$`l`$ increment is supported within physical radius $`2l`$ (also include the PXP guards). For $`j>l`$,

```math
0\le z_j-1\le (z_1-1)9^{-(j-1)}.
```

The formula for $`g`$ is Lipschitz on the compact box of possible $`z`$ values. The unresolved amplitude error is $`O(9^{-l})`$ uniformly in $`N`$. Thus the step increments are absolutely summable even with an additional factor proportional to their range, which bounds the sum of interaction norms meeting a given site. Truncation after $`m-1`$ gives the exact generator on the ring. The rule uses the same coefficients in every volume and does not tune a system-size term.

For a more explicit link to the local root correction program, expand the controls in products of consecutive occupied strings $`D_i^\pm(j)=\prod_{a=1}^j n_{i\pm2a}`$ with $`D_i^\pm(0)=1`$. The event of first gap at $`j`$ is $`D_i^\pm(j-1)-D_i^\pm(j)`$ and the unresolved event is $`D_i^\pm(l)`$. In finite volume use $`l`$ capped by $`m-1`$. Each new step therefore uses only $`O((l+1)^2)`$ decorated flips with coefficients bounded by a constant times the sup norm of its increment. This also proves absolute summability in this expanded basis.

One can generate these directions by the individual local double commutators in the root relation, retaining summands before tying the coefficients. Here are details modulo nonzero signs and scalar multiples. Write $`Z_i=P_i-n_i`$. The same-site bracket $`[F_i,F_i^\dagger]`$ is $`\pm Z_iP_{i-1}P_{i+1}`$. Commuting the neighboring such bracket with $`F_i`$ gives $`P_{i+2}F_i`$ or $`P_{i-2}F_i`$, hence also its occupied version by subtraction. At the same center, for diagonal decorations $`D,E`$ independent of the center, $`[[D F_i,F_i^\dagger],E F_i]`$ is $`\pm2DE F_i`$ when the decorations commute with the guards, as here.

To extend a string to the right set $`j=i+2`$. If $`M F_j`$ has the shorter right string starting at $`j+2`$, the bracket

```math
[[P_i F_j,M F_j^\dagger],F_i]
```

is up to sign $`Z_jP_{j+1} M F_i`$. This follows by using the same-site bracket at $`j`$, with $`P_{j-1}`$ already a guard of $`F_i`$. Multiply this decoration by $`n_j`$ using the preceding same-center rule. Since $`n_jP_{j+1}=n_j`$ on allowed configurations, this gives $`n_j M F_i`$ up to sign. Reflection and same-center multiplication generate both strings. No string used here runs through its own center. Wrapped overlaps of the two strings only duplicate diagonal projectors.

Thus the required directions lie in the recursive local commutator basis. More explicitly the coefficient rule above picks a particular sequence in that basis, allowing its local terms to be resolved separately and stored for subsequent brackets. It is an existence result for quasi-local corrections. It does not prove convergence of an algorithm constrained to add only one scalar times the entire summed defect, or of a prescribed greedy finite-size optimization.

## 5. Dynamics and checks

On the tower $`H=\sqrt2 S^x`$. The survival probability from the bottom is $`\cos^{2N}(t/\sqrt2)`$, with perfect transfer at $`\pi/\sqrt2`$ and return at $`\sqrt2\pi`$. These are times of the deformed Hamiltonian. Uniform locality alone does not bound the global fidelity loss of a fixed finite truncation independently of volume.

The check uses integer counts of all legal orderings via an independent subset recursion, not products of run volumes. For every edge through size 20 it compares the squared matrix element as a rational number, checks both stochastic sums and verifies normalization on every layer.

## Context and sources

Bull, Desaules and Papic pose the broken-algebra program. Pandey and Bar Lev derive alternating-permutation fractions for the bare forward approximation. Here both completed and remaining flip orders enter the amplitudes, which changes the Hamiltonian itself. The equal spacing and the decoupling from the rest of the Hilbert space are exact at finite size. The Hermitian construction differs from the non-Hermitian embedding discussed in the scar review.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2705) · [arXiv 2001.08232](https://arxiv.org/abs/2001.08232) · [arXiv 2611.36263](https://arxiv.org/abs/2611.36263) · [arXiv 2206.11528](https://arxiv.org/abs/2206.11528)
