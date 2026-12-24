# Covariant branch costs on proper-time laboratories with exact surface transport

A relativistic resource definition for subregions of a field theory after a preparation event. It counts local laboratory unitaries with invariant resolution and fixes the same physical tests across slice descriptions.

The entire attainable budget profile is Lorentz invariant, including both threshold complexities and all acceptable decompositions. In a split net a family of $`m`$ records of one binary variable has exact costs one and $`m`$ for the two tests.

## Resources

Work in a covariant Minkowski field net with local von Neumann algebras in a covariant representation. Specify a preparation event $`o`$, an age $`\tau>0`$ and a proper laboratory radius $`\ell>0`$. In the open future cone take the hyperboloid $`H(o,\tau)`$ of future proper time $`\tau`$. Use its induced Riemannian metric. The hyperboloid is Cauchy for the open cone in Milne coordinates, not for all Minkowski space. The construction only needs the local diamonds of its bounded balls.

A primitive is a unitary of the algebra of the open causal development of any geodesic ball of radius at most $`\ell`$ on this hyperboloid. A word of length $`k`$ is a product of $`k`$ primitives. This charges a fixed local laboratory rather than a field mode of unbounded extent. It allows overlapping successive gates as in algebraic circuit complexity. Spacelike disjoint gates commute. For separated balls their developments are causally disjoint, by the Cauchy property. The ambient cone is causally convex.

For orthonormal branches $`a,b`$ minimize the length to meet, respectively,

```math
|\langle a,Ua\rangle-\langle b,Ub\rangle|/2\ge 1-e,\qquad
 (|\langle a,Ub\rangle|+|\langle b,Ua\rangle|)/2\ge e .
```

Use infinity for an empty set. Require finite distinction and interference cost at least the distinction cost plus a prescribed positive budget for each pair. This includes exact superselection without subtracting two infinities.

## Covariance versus dynamics

For a proper orthochronous Poincaré transformation $`g`$, the spacetime isometry sends a ball and its development to just the corresponding objects at $`go`$ and unchanged $`\tau,\ell`$. Conjugation by the implementing unitary is a length-preserving bijection on words by covariance and the inverse transformation. Both amplitudes in each score are preserved on transforming the vectors. Consequently the entire set of good decompositions transforms by applying this unitary to every component with coefficients unchanged. Even translations are allowed when the event is carried along.

For arbitrary Cauchy-surface descriptions of the **same experiment**, use the time-slice isomorphisms. Concretely if $`\iota_\Sigma`$ identifies the algebra of a neighborhood of $`\Sigma`$ with the spacetime algebra, the representative of any tested word is $`\iota_\Sigma^{-1}(U)`$. Its charged length is the length in the above spacetime catalog. Passing to $`\Sigma'`$ uses $`\iota_{\Sigma'}^{-1}\iota_\Sigma`$ on operators and the inverse pullback on states. One may keep all vectors in the same representation by composing the representation with $`\iota_\Sigma`$. In particular this does not assume unitary implementability of arbitrary functional evolution in a fixed canonical chart. Matrix elements and all branch tests are unchanged. For a free field the slice representative is also obtained by moving smeared solutions to the slice using the field equation. Replacing the catalog with fresh small coordinate boxes after evolving the state would test a different physical resource.

## A sharp nontrivial example

Choose $`m`$ small ball laboratories of radii $`r<\ell`$ whose centers have pairwise distance greater than $`2(\ell+r)`$. Use a local qubit matrix algebra inside each, for instance by nested split collars in a free massive scalar net. These commuting matrix factors generate a copy of the full $`m`$-qubit matrix algebra represented with multiplicity. Take the two vectors with all qubit labels zero or all one and the same normalized multiplicity vector. A single local Z distinguishes exactly. A primitive can intersect at most one record ball on the hyperboloid. Thus a word of length less than $`m`$ commutes with a Z on an untouched record, so both transition elements vanish. Multiplying the $`m`$ local X operations interchanges the branches exactly. The gap is $`m-1`$ in every frame for any $`0<e<1/2`$. This construction uses special vectors, without postulating perfect records in the vacuum.

## Context and sources

Taylor–McCulloch supply the two costs, Riedel poses the covariance issue and Weingarten motivates proper-time geometry. I define the resource directly in a local net. My [#6611](https://github.com/OpenRSI-Foundation/physics-commons/issues/6611) concerns agreement of record projections, whereas here the optimization runs over local unitary circuits. No prior Commons solution to this question was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14038) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545) · [arXiv 1904.04051](https://arxiv.org/abs/1904.04051) · [arXiv 1501.02682](https://arxiv.org/abs/1501.02682)
