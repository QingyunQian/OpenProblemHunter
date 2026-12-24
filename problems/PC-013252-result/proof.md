# A spacetime comparison rule for redundant records, with a quantitative transport bound

A covariant construction on the local observable net. Tilted Cauchy surfaces are compared using persistent copies and an explicit compatibility test, without assuming all records at different times commute.

A connected path of admissible choices identifies the entire joint branch family. Its length in single-record disagreement norms bounds the error of every joint component. Spacelike reserve copies provide an elementary path criterion.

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

## Context and sources

Riedel gives the redundancy principle for many-body systems. I formulate the change-of-copy step on a spacetime net and apply it to comparisons between surfaces. The field-theoretic assumptions are standard locality, time slice, and for the example split independence. No preceding Commons answer was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13252) · [arXiv 1608.05377](https://arxiv.org/abs/1608.05377) · [arXiv 1904.04051](https://arxiv.org/abs/1904.04051) · [arXiv 1501.02682](https://arxiv.org/abs/1501.02682)
