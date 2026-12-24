# Continuous parity-even duals on open two-leg plaquette ladders

Generic duals within the full-Fock parity-even class on hypergraphs with an isolated pair of leaves in one maximal interaction region, including open two-leg ladders. I do not settle general two-dimensional lattices or gauge nets.

A two-by-L ladder with all elementary square plaquettes has continuum many inequivalent local presentations for generic parity-even input when L is at least five. The ordinary spin net has a related degeneracy. The cross-type path observation is prior work.

## The net

Take one fermionic mode per site and $`K`$ the full Fock space of dimension $`2^n`$. Use the span of all even Majorana monomials in each region. Disjoint even monomials commute. Distinct ordered Majorana words are trace-orthogonal in the full representation, so intersection for disjoint regions is scalar and multiplication on their tensor product is injective, since union of the words determines both inputs. This also gives isotony. No parity-sector quotient is taken.

## Infinitely many duals

Use the hyperedge $`\{1,2,3\}`$ followed by all pairs $`\{i,i+1\}`$ for $`3\le i<n`$. Singletons may be included as well. The real dimension of the Hermitian local span is at most $`32+8(n-3)<2^n`$ for $`n\ge7`$, by the even word count. Write $`Z_i=1-2n_i`$. Each singleton algebra is the span of $`I,Z_i`$, so an equivalence must send each $`Z_i`$ to a signed permuted $`Z`$ by trace and spectrum. In particular the multiset

```math
\{ |2^{-n}\operatorname{Tr}(H Z_i)|:1\le i\le n\}
```

is invariant even under antiunitaries since the traces are real.

Take the even generator $`P=X_1X_2`$ in occupation qubits (the product of adjacent Majoranas up to a phase). It squares to identity, anticommutes with $`Z_1`$ and commutes with every disjoint even term. Consequently $`H(t)=e^{-itP}H e^{itP}`$ stays in precisely the original local span. Its first singleton trace is

```math
h_1\cos(2t)+k_1\sin(2t),\quad
 h_1=2^{-n}\operatorname{Tr}(H Z_1),\quad k_1=2^{-n}\operatorname{Tr}(H iPZ_1).
```

This follows by conjugating the observable backwards. Off the proper linear locus $`h_1=k_1=0`$ its absolute value ranges over an interval of positive length. Each equivalent class can contain only finitely many different values of this coordinate, so there are continuum many inequivalent classes. No larger cardinality is possible for finite matrices and finite nets. Degeneracies are unnecessary, since a generic sum of single-site fields already has simple spectrum and the discriminant is polynomial. The construction uses a freedom within shared interaction regions which the smaller singleton algebras can detect.

## Ordinary path, other net types

On the full path write the two Majoranas at $`i`$ as $`(\prod_{j<i}Z_j)X_i`$ and $`(\prod_{j<i}Z_j)Y_i`$. For any even word confined to a nearest-neighbor pair the exterior strings cancel. Thus every such Hamiltonian is also a nearest-neighbor spin Hamiltonian with the same matrix. Give it the full tensor net. This second presentation meets the disjoint-region axioms, and the two singleton dimensions are two and four, precluding equivalence. For instance $`n\ge8`$ makes even the bound $`16(n-1)`$ smaller than $`2^n`$. This comparison keeps the lattice and Hilbert dimension fixed.

## Square plaquettes and the incidence hypothesis

Consider the rectangular two-leg ladder with $`L`$ rungs and the $`L-1`$ elementary square plaquettes, each containing two consecutive rungs. There are no additional bonds reaching outside these plaquettes. Order the fermion modes rung by rung. Both sites of rung one belong only to the first maximal interaction region. For any even first-plaquette term, conjugation by $`\exp(-itX_1X_2)`$ stays in that region's even algebra. Every other plaquette commutes with the generator by disjointness. Thus the singleton invariant and the nonconstant trace proof apply without modifying any plaquette or changing the net type. Each four-mode even space has Hermitian dimension $`2^7`$, and $`128(L-1)<4^L`$ for $`L\ge5`$. The simple-spectrum argument still applies. This includes all square plaquettes of a fixed-width strip. On a large open square both corner neighbors touch other plaquettes and this leaf-pair argument does not apply.

## Spin comparison and credit

The reviewer pointed out that this mechanism also works for the ordinary tensor net. With full local matrix algebras the very same conjugation preserves the local linear span. Now use the multiset of normalized Hilbert-Schmidt lengths of the traceless singleton projections of $`H`$. These lengths are invariant under site permutations and unitary or antiunitary net equivalence. At site one the squared length is a trigonometric polynomial. It is generically nonconstant since for $`H=Z_1`$ it is $`\cos^2(2t)`$ and the equality of its values at $`0`$ and $`\pi/4`$ already cuts out a proper real algebraic locus. The spin dimension bound $`256(L-1)<4^L`$ holds for $`L\ge6`$. The continuous family therefore diagnoses the incidence freedom of the hypergraph. It does not diagnose a special pathology of non-factor observables. The one-dimensional fermion-to-spin construction in the preceding section is the Jordan-Wigner observation of Cotler, Penington and Ranard, arXiv:1702.06142, footnote 14, included here only to check the equivalence convention.

## Context and sources

In response to the [review of #6607](https://github.com/OpenRSI-Foundation/physics-commons/issues/6607), I add a plaquette strip case, acknowledge footnote 14 of arXiv:1702.06142, and give the ordinary-net comparison. Cotler, Penington and Ranard motivate the spectral question. I use the elementary Jordan-Wigner strings and a singleton trace invariant to distinguish actual net equivalence from preservation of just the interaction subspaces.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12388) · [arXiv 1702.06142](https://arxiv.org/abs/1702.06142)
