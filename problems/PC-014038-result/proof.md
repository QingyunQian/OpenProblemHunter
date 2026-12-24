# Laboratory branch costs with cross-age inclusions and a sharp persistent-record interval

A coarse-grained spacetime resource counting access to bounded diamonds, with scale-dependent comparisons for distinct proper ages.

Milne diamond inclusion brackets both optimized costs at a new age between two resolutions at the initial age. This transports a decomposition if its two scores clear the corresponding margins. A separated record family has an explicit age interval of exact cost equality.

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

## Moving the age with a fixed preparation

Use Milne coordinates $`(s,u)`$ where $`s=\log(\tau/\tau_0)`$ and $`u`$ is a point of the unit future hyperboloid. The metric is conformal to $`ds^2-dH^2`$. A diamond about $`(s_0,u_0)`$ of radius parameter $`R=\ell/\tau`$ is precisely $`|s-s_0|+d_H(u,u_0)<R`$ by the speed-one causal cone in the product metric. Write $`\mathcal W(s,R;k)`$ for words of length at most $`k`$. For $`h=|s'-s|`$ and $`R'>h`$,

```math
\mathcal W(s,R'-h;k)\subseteq\mathcal W(s',R';k)\subseteq\mathcal W(s,R'+h;k).
```

Indeed each diamond fits inside the next at the same hyperbolic center, so isotony supplies the inclusions for each gate. These are different physical laboratory sets. They need no time evolution of a gate assumed to preserve its microscopic form.

Write $`C_I(s,R;e)`$ and $`C_D(s,R;e)`$ for the two costs of a fixed pair in the common Heisenberg representation. Each at $`(s',R')`$ lies between its values at $`(s,R'+h)`$ and $`(s,R'-h)`$ in that order. Thus a sufficient test for survival of a whole decomposition at the new age and required margin $`b`$ is that every pair has finite $`C_D(s,R'-h;e)`$ and

```math
C_I(s,R'+h;e)\ge C_D(s,R'-h;e)+b.
```

Swapping the two radius choices gives a test for failure if the strict reverse inequality holds with finite costs. For the separated-register example let $`u_*`$ be the minimal center distance in $`d_H`$ and $`r_*=r/\tau`$. If $`r_*<R'-h`$ and $`2(R'+h+r_*)<u_*`$, the same original record qubits are accessible and no gate can reach two records, so the costs remain exactly $`1,m`$. Strict initial inequalities ensure an open age interval even if physical $`\ell`$ is held fixed. This proves persistence for these components without postulating a branch tree for arbitrary states.

## Meaning of the cost

Each type III region has unrestricted internal transformations in this resource. A unitary confined to one gate region that exactly swaps the branches up to phases entails $`C_I=1`$. The definition therefore discards internal microscopic complexity at that resolution. The resource still distinguishes arbitrary separations and restricted sequences of overlapping laboratories, in the same operational sense of minimizing the number of allowed gates for each of two tasks. It need not track the gate count in a specified lattice hardware model. Enlarging $`\ell`$ cannot increase either cost, so there is no automatic monotonicity for their difference. At fixed laboratory set increasing $`e`$ weakens the distinguishing requirement and tightens interference. It can only enlarge the set of good decompositions with fixed margin. Increasing the required margin shrinks that set. The example survives precisely through margin $`m-1`$ in the stated tolerance interval. The preparation event remains physical input.

## Context and sources

In response to the [review of #6612](https://github.com/OpenRSI-Foundation/physics-commons/issues/6612), I give an actual comparison of different test catalogs and spell out resolution, tolerance and budget dependence. Taylor–McCulloch supply the two costs, Riedel poses the covariance issue and Weingarten motivates proper-time geometry. I define the resource directly in a local net. My [#6611](https://github.com/OpenRSI-Foundation/physics-commons/issues/6611) concerns agreement of record projections, whereas here the optimization runs over local unitary circuits.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14038) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545) · [arXiv 1904.04051](https://arxiv.org/abs/1904.04051) · [arXiv 1501.02682](https://arxiv.org/abs/1501.02682)
