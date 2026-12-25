# Every local quench admits exact exponentially splitting branch trees under the pairwise gate tests

Existence, typicality and exponential proliferation under the two stated proxies with explicit weight cutoffs. The split schedule is not identifiable by those tests.

For every initial vector and every uniformly bounded local Hamiltonian, including chaotic ensembles, I construct a tree with exact parentage, $`K^s`$ equal-weight descendants after $`s`$ splits and a gate gap linear in $`N`$ throughout a time interval of order $`N`$. Success probability is one. Even with a fixed positive weight cutoff one can force any fixed number of rounds. This is a degeneracy of the existential test.

## Quantifiers

Fix $`0<\epsilon<1/2`$. Choose an integer $`k`$ with $`K=2^k>128/\epsilon^2`$. For $`N`$ qubits assume terms on at most $`q`$ sites, with $`\sum_{X\ni j}\|h_X\|\le J`$ for every site and fixed $`q,J>0`$. Drop identity constants. No randomness or scrambling estimate will be needed. The theorem applies in particular to any ensemble of such quenches and preparations spanning energies or slow variables.

There are $`S=\lfloor N/(6k)\rfloor`$ splitting rounds at equally spaced times, starting at any desired time. A round replaces each branch by $`K`$ children. At level $`s`$ every global weight is $`K^{-s}`$. One can stop after any earlier round. The gate gap at every time from the first split through one interval after the last is at least $`\lfloor N/96\rfloor-1`$ for all sufficiently large $`N`$. The interval duration is positive and independent of $`N`$.

## Constructing simultaneous labels

At a split, evolve the previous branches to the split time. Call the resulting orthonormal vectors $`p_i`$, $`1\le i\le m=K^{s-1}`$. At the first split there is just the actual state. Give each of the $`mK`$ future children a different binary prefix of length $`sk`$. Write $`n=N-sk\ge5N/6`$ and $`d=\lfloor N/12\rfloor`$.

In the suffix select $`mK(m+1)`$ different binary words, **all** at mutual Hamming distance at least $`d`$. Greedy removal of radius $`d-1`$ balls works. The required count is at most $`2^{1+N/3}`$, whereas the available count is at least

```math
2^n/\sum_{j<d}\binom nj\ge 2^{n(1-h_2(1/10))}.
```

Here $`h_2`$ is binary entropy in bits and $`(5/6)(1-h_2(1/10))>1/3`$. The volume bound follows by weighting the binomial sum with a Bernoulli law of parameter $`1/10`$.

Reserve $`m+1`$ of the suffix words for each prefix. In their span with that prefix, the $`m`$ linear conditions of orthogonality to every $`p_i`$ leave a unit vector $`v_{ia}`$. Different labels have orthogonal vectors. Each pair is perfectly distinguished by one prefix Pauli $`Z`$. No operator supported on fewer than $`d`$ sites has a cross element between different labels, since an untouched suffix bit differs for every term of the matrix element.

## Center the family

Define

```math
\bar v_i=K^{-1}\sum_{a=1}^K v_{ia},\qquad
u_{ia}=p_i/\sqrt K+v_{ia}-\bar v_i .
```

Within a family the centered Gram matrix is $`I-\mathbf1\mathbf1^\dagger/K`$, and the parent term fills its missing rank-one direction. Families for different parents remain orthogonal. In particular

```math
p_i=K^{-1/2}\sum_a u_{ia},\qquad
\langle p_j|u_{ia}\rangle=\delta_{ij}/\sqrt K,\qquad
\|u_{ia}-v_{ia}\|=\sqrt{2/K}=r .
```

This gives exact reconstruction, exact parentage and the claimed weights by induction. No operation is applied to the system. The large label terms cancel coherently inside a family.

## Persistence between rounds

Let $`U(t)`$ be the actual evolution after a split. Both labels and children are evolved with the same $`U`$, preserving their distance. Choose the interval length

```math
0<\Delta\le\min\{\epsilon/(8J),1/(1000 e qJ)\}.
```

For a prefix $`Z`$, $`\|U^\dagger ZU-Z\|\le2Jt`$ by the local commutator. Thus half the difference of the children's expectations is at least $`1-2r-2Jt>1-\epsilon`$ throughout. So $`C_D\le1`$.

For any circuit $`V`$ of at most $`\lfloor N/96\rfloor`$ gates its support has size at most $`N/48`$. Expand both surrounding evolutions in $`U^\dagger VU`$ to order $`l=\lfloor N/(64q)\rfloor`$. Every product in the truncated expression has support at most $`N/48+2ql<d`$ for large $`N`$. Therefore all label cross terms vanish in this expression. Each exponential has truncation error at most

```math
R=\frac{(NJt)^{l+1}}{(l+1)!}\le (eNJt/(l+1))^{l+1}
```

by the integral Taylor remainder on the imaginary axis. This is exponentially small uniformly over the interval. Each directed child cross element is at most $`2r+2R+R^2<\epsilon`$. The estimate holds simultaneously for every choice of gates. This proves the gap, also just before the next split.

## Counting and interpretation

With cutoff $`K^{-S}`$ every component counts, so the population grows by a fixed factor every $`\Delta`$ through times proportional to $`N`$. An inverse-polynomial cutoff permits order $`\log N`$ rounds. With fixed cutoff $`p_*`$ the construction counts through $`\min(S,\lfloor\log_K(1/p_*)\rfloor)`$ rounds, and no decomposition can count more than $`1/p_*`$ components. For example one can fix $`p_*=K^{-2}`$ for two successive rounds independently of system size.

All these events hold for every draw. The onset can be scheduled even at the initial time. The construction also works for zero Hamiltonian. Consequently proliferation in the existential sense of the question supplies no evidence for a preferred branching rate due to scrambling. A requirement on collective interference, on the cost to find the branches, or on their weights relative to the pairwise tolerance could distinguish a stronger physical conjecture.

## Context and sources

Taylor and McCulloch introduce the pairwise gate proxies and discuss dynamical branching. I construct a centered orthogonal family around each parent and protect the labels with separated computational words. It works during the actual uninterrupted evolution without any recovery operation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15817) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663)
