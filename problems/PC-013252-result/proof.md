# Comparing redundant records across boosted surfaces with a separating free-field example

An operational comparison rule for common records, with an explicit finite-energy free-field realization. No general existence or uniqueness of a branch decomposition is assumed.

A path of commuting selections bounds the disagreement of joint components. Two spacelike field detectors on tilted surfaces in a locally separating coherent preparation have an explicit Gaussian disagreement cost tending to zero.

## Rule

Use the common Heisenberg representation of a covariant net and a unit vector $`\Psi`$. A copy of a finite classical label $`j`$ is a local PVM $`P_{j,r}^a`$ in a bounded spacetime laboratory. Identify outcome names by calibration. A copy is accessible at a surface if it has a representative in a specified neighborhood of a patch of that surface. A laboratory observable in the domain of dependence of the patch can equivalently be represented near the patch by the time-slice axiom. All comparisons below are made after inclusion in the common algebra.

For a single label the mismatch between two candidate copies at outcome $`a`$ is

```math
d^a_j(r,s)=\|(P_{j,r}^a-P_{j,s}^a)\Psi\|.
```

This does not demand joint measurability of timelike copies. For commuting copies its square is precisely the probability that their two yes/no indicators disagree. It can also be bounded by a sum along spacelike comparison links, using a remote copy on both comparisons. This is useful when the two local readouts themselves cannot be jointly tested.

An admissible selection $`r`$ uses one copy per label with mutually commuting PVMs, in particular those from mutually spacelike laboratories. The joint components are

```math
v_r^{\mathbf a}=\left(\prod_j P_{j,r_j}^{a_j}\right)\Psi .
```

They sum to $`\Psi`$ and are orthogonal for distinct strings. Connect two selections if they differ in one copy. Give that edge cost $`\max_a d_j^a(r_j,s_j)`$. Identify two surface descriptions of the same persistent record family whenever there is a finite zero-cost path between their selections, permitting intermediate copies in spacetime. For imperfect records use the shortest path infimum as an error certificate.

## Proof and normalization

Across an edge, commute the changed factor to the right in each product. It is unnecessary to commute the two alternative factors with each other. The other factors give the same norm-one or zero contraction. Thus

```math
\|v_r^{\mathbf a}-v_s^{\mathbf a}\|\le d_j^{a_j}(r_j,s_j).
```

Summing along any path bounds the joint error by its cost $`D`$. Every probability changes by at most $`2D`$. If both weights exceed $`p>0`$ the normalized vectors differ by at most $`2D/\sqrt p`$ by adding and subtracting the same normalization. In particular zero-cost transport is independent of path even if no single surface contains all the copies used during transport. To compare different label lists, sum the components over labels absent on one side before applying the common-label test.

For example take one mutually spacelike reserve family of copies, each spacelike to all *other* labels in both selections. Switch the old selection to the reserves one label at a time, then switch to the tilted selection. This uses at most twice the number of labels in comparisons, and does not require spacelike separation between old and new readouts of different labels. For a second example, take separated laboratories whose causal developments contain readouts reconstructible on both surfaces. Their two representatives are the same algebra elements, so all costs vanish.

## Covariance and nonvacuity

Under any Poincaré transformation transform the state, regions, patches and observables together by the implementing unitary. Every edge, cost, weight and normalized ray is carried to its counterpart. In particular passive boosts leave the test unchanged. A physical change to a different surface in the same solution instead uses the comparison rule. No preferred simultaneity is involved.

In a split field net with finitely many separated laboratories admitting matrix units, choose one local qubit factor per copy in disjoint collars. These commuting factors generate a tensor product of matrix algebras, represented with multiplicity. A vector with a GHZ register across the copies of each label, tensored with a multiplicity vector, has exact records in their diagonal projections. This specific state is not separating for the joint laboratory algebra. Indeed if the state were separating there, exact equality on the vector would imply equality of the operators, which for independent copies means scalar projections. The norm version is consequently essential when working with separating states.

## A separating state and two tilted readouts

Take the massive real scalar field with mass $`m>0`$ in Minkowski space and the surfaces $`T=0`$ and $`T=v x_1`$ with $`v=1/2`$. Put lab centers at $`(T,x_1)=(0,-d)`$ and $`(d/2,d)`$, with $`md<1`$ and other coordinates zero. Choose real nonnegative smooth test functions $`f_1,f_2`$ of sufficiently small spacetime support about the two centers, in the respective neighborhoods of the surfaces. Their supports are spacelike separated and contained in $`|mT|<1`$. Use normalized smears $`X_j=\Phi(f_j)/\sigma_j`$ with $`\sigma_j^2=\langle\Omega,\Phi(f_j)^2\Omega\rangle>0`$. The local PVMs are the spectral projections $`P_j^+=1_{[0,\infty)}(X_j)`$ and $`P_j^-=I-P_j^+`$. The joint vacuum law is normal with unit variances and correlation $`r=\langle\Omega,X_1X_2\Omega\rangle`$ by the free-field Weyl characteristic function. One can choose translated bumps giving $`|r|<1`$ by strict Cauchy-Schwarz on the mass shell.

Take real smooth compact Cauchy data equal to one with zero velocity on a ball containing the backward or forward light footprints of the labs at zero. The corresponding finite-energy solution $`h`$ equals $`\cos(mT)`$ there by finite propagation. A Weyl displacement of the vacuum by $`\pm A h`$ shifts the joint means to $`\pm(a_1,a_2)`$ with $`a_j=A\int f_j h/\sigma_j>0`$ and leaves the covariance fixed. Purify the equiprobable mixture by a spectator qubit,

```math
\Psi=(|0\rangle|Ah\rangle+|1\rangle|-Ah\rangle)/\sqrt2.
```

This vector is separating for the bounded laboratory field algebra acting trivially on the flag. If a field operator in that algebra kills it, it kills each coherent vector. Conjugating by the displacement preserves the local algebra by the scalar phase action on Weyl operators. The vacuum is separating there by locality and cyclicity for the nonempty spacelike complement. This argument does not assert separation for the full field-plus-flag algebra.

With $`\Phi_1,\Phi_2`$ the standard Gaussian and bivariate Gaussian distribution functions, the direct path replacing the first copy by the second has cost

```math
D=\sqrt{\Phi_1(-a_1)+\Phi_1(-a_2)-2\Phi_2(-a_1,-a_2;r)}.
```

Indeed, in the positive flag component sum the two single negative probabilities and subtract twice their intersection. The negative component gives the same disagreement by inversion. Both yes and no edges have that cost, and the triangle inequality makes the direct path shortest. Each selected branch has weight $`1/2`$ by symmetry. For $`a_j\ge6`$, the elementary Gaussian tail bound gives $`D\le\sqrt{2e^{-18}/(6\sqrt{2\pi})}<4.6\,10^{-5}`$. Any additional labels localized spacelike to both detectors can be held fixed in that step. More copies of the same label can be placed in sufficiently separated labs with positive mean profile, so one may compare redundant families rather than only two probes.

## Relation to earlier prescriptions

The 2016 redundancy construction of Riedel motivates identifying components from different records. The comparison here supplies the change-of-copy error across spacetime regions, with no assumption that all candidate records commute. The cited arXiv:2105.04545 is by **Don Weingarten**. It uses complexity minimization with a branching penalty and treats relativistic hypersurfaces. Riedel's later arXiv:2506.15663 discusses the covariance issue and Weingarten's approach. The present fixed-record rule does not optimize their functionals or derive a global history. It certifies agreement of already specified alternatives in a common field representation.

## Context and sources

In response to the [review of #6611](https://github.com/OpenRSI-Foundation/physics-commons/issues/6611), I add a free massive field calculation and distinguish spatial redundancy from complexity minimization. Riedel gives the redundancy principle for many-body systems. I formulate the change-of-copy step on a spacetime net and apply it to comparisons between surfaces. The field-theoretic assumptions are standard locality, time slice, and for the example split independence.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13252) · [arXiv 1608.05377](https://arxiv.org/abs/1608.05377) · [arXiv 1904.04051](https://arxiv.org/abs/1904.04051) · [arXiv 1501.02682](https://arxiv.org/abs/1501.02682) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663)
