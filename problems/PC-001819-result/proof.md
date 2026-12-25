# [PC-1819 · Survival intensity and operational causality for uniformly aligned Minkowski diamonds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** A complete realization for the specified model in Minkowski spacetime. Every diamond is aligned with one fixed uniform velocity field. Spins are comoving and do not propagate between sites. This does not treat event-dependent directions such as the curvature or matter prescriptions in arXiv:2608.26474.

In $`3+1`$ dimensions the surviving intensity is $`\lambda\exp(-7\lambda V_3 a^4)`$ for diamond half-duration $`a`$ and unit ball volume $`V_3`$. Ordering is consistent. Two causally ordered collapse generators fail to commute almost surely only when they share at least one spin worldline on which both weights are nonzero, and this condition is sufficient for independent continuous uniform axes. Pairs with disjoint active support commute. I give a positive density of overlapping ordered pairs. The unobserved measurement channel is a mixture of sitewise unitaries. Ordinary averaged interventions cannot signal across spacelike separation, including for entangled initial data.

The reviewer's separation of 3a in rest time and 2.5a in distance is timelike but has disjoint supports. The noncommutation statement has been corrected throughout. Collapse labels are latent, the geometry and marks are exogenous, and local Hamiltonians act separately at each site.

## Geometry and order

Take Minkowski space in $`1+d`$ dimensions, speed of light one, with a medium of fixed future unit velocity $`u`$. The region at $`x`$ is the closed diamond between $`x-au`$ and $`x+au`$. Use homogeneous spacetime Poisson intensity $`\lambda>0`$. Delete both candidates in every conflicting spacelike pair, testing all pairs in the original realization. Timelike center pairs retain their ordinary order. Boundary coincidences between random centers are null almost surely.

In the medium rest coordinates let the second center be later by $`t\ge0`$ and spatial distance $`r`$ away. A causal arrow from the first diamond to the second exists precisely when $`r\le 2a+t`$, by testing the earliest and latest tips. The reverse arrow requires $`r\le 2a-t`$. Thus any one-way relation agrees with increasing center time. Unrelated diamonds commute in the model below, and equal center times a.s. do not arise. In particular there is no cycle left by the rule.

The two-way spacelike conflict set has volume

```math
W_d=2V_d\int_0^a[(2a-t)^d-t^d]\,dt
=\frac{2V_d(2^{d+1}-2)}{d+1}a^{d+1}.
```

A typical point sees a Poisson process of other candidates, hence survives with probability $`\exp(-\lambda W_d)`$. Equivalently integrate the Poisson insertion identity against the indicator that the translated conflict set is empty. Translation ergodicity gives the stated positive intensity also as a large-box density. The same computation holds in the interior of a future half-space with initial data, beyond the exclusion range of the initial slice.

## Collapse and operational test

Choose comoving spin worldlines on a rest lattice of spacing below $`a/\sqrt d`$, with arbitrary local one-site Hamiltonians $`H_j(t)`$ on each worldline and no intersite propagation. At the central rest slice of each retained event $`x`$ use a real smooth radial weight $`w_{xj}`$ positive inside radius $`a`$ and zero outside (for example, by integrating a positive interior spacetime bump down each comoving line), so actual operation support lies strictly inside the assigned diamond. To allow genuinely noncommuting collapses on overlapping support, attach to each Poisson candidate $`x`$ an independent covariant mark $`\mathbf{n}_x\in S^2`$ (drawn i.i.d. uniformly on the unit sphere in the medium rest frame, transforming with the frame and independent of all experimental choices) and define the collapse observable

```math
Q_x=\sum_j w_{xj}\,(\mathbf{n}_x\cdot\boldsymbol{\sigma}_j)
```

on the finitely many spins whose worldlines cross the diamond at $`x`$. Whenever two causally ordered retained events $`x\prec y`$ share a worldline $`j`$ with $`w_{xj}w_{yj}\ne0`$, their commutator $`[Q_x,Q_y]=2i\sum_j w_{xj}w_{yj}(\mathbf{n}_x\times\mathbf{n}_y)\cdot\boldsymbol{\sigma}_j`$ is nonzero almost surely. This statement concerns the generators at their event slices. At a common time, transport just rotates the marks by deterministic site rotations, so almost-sure noncommutation on a shared active site still holds. Disjoint supports always commute. The order can affect the joint state. Meanwhile, wholly spacelike retained diamonds intersect disjoint sets of timelike worldlines (since no timelike line contains two spacelike points), so their collapse operators act on disjoint tensor factors and commute automatically, making the time-ordered evolution unambiguous along any linear extension of the surviving acyclic partial order.

With finite $`s>0`$ the selective Born instrument at $`x`$ has Kraus density

```math
K_{z,x}=(2\pi s^2)^{-1/4}\exp[-(z-Q_x)^2/(4s^2)].
```

It reduces superpositions of distinct weighted magnetizations along $`\mathbf{n}_x`$. The collapse outcome $`z`$ is latent, not an externally readable meter at the center, and the lattice, medium velocity, marks and events transform covariantly together.

Integrating over $`z`$ multiplies each $`Q_x`$ matrix element of eigenvalue difference $`b`$ by $`e^{-b^2/(8s^2)}`$. Equivalently, the nonselective collapse channel at $`x`$ has the exact Gaussian random-unitary representation

```math
\Phi_x(\rho)=\int_{-\infty}^{\infty} K_{z,x}\,\rho\,K_{z,x}^\dagger\,dz
=\mathbb{E}_{\xi_x}\!\left[U_x(\xi_x)\,\rho\,U_x(\xi_x)^\dagger\right],\qquad
U_x(\xi_x)=\exp(-i\xi_x Q_x)=\bigotimes_j \exp\!\big(-i\xi_x w_{xj}\,\mathbf{n}_x\cdot\boldsymbol{\sigma}_j\big),
```

with independent centered Gaussian angles $`\xi_x\sim\mathcal{N}(0,1/(4s^2))`$. For each fixed realization of $`\xi_x`$, $`U_x(\xi_x)`$ is a strict tensor product of single-worldline unitaries, even though $`\xi_x`$ and $`\mathbf{n}_x`$ are shared across all spins inside the diamond. Between consecutive events, free evolution under $`\sum_j H_j(t)`$ is likewise a strict tensor product $`\bigotimes_j W_j(t_2,t_1)`$ of single-worldline unitaries. This product-unitary representation applies to the nonselective channel only.

Allow ordinary point instruments on individual worldlines, local ancillas and classical feedforward along causal paths, with no access to collapse labels. Start on any finite initial Cauchy slice with an arbitrary (possibly entangled) multipartite state. Condition on the entire retained event geometry $`\{x_k\}`$, all independent axis marks $`\{\mathbf{n}_{x_k}\}`$, and all auxiliary Gaussian angles $`\{\xi_{x_k}\}`$, whose joint distribution is independent of every experimental choice. In any such fixed realization, the non-commuting collapses and local Hamiltonians compose in the covariant partial order into a single-worldline factorized unitary $`\bigotimes_j V_j`$ across every collapse-free or collapse-bearing step, where $`V_j`$ is the exact time-ordered product of the single-site unitaries $`\exp(-i\xi_{x_k} w_{x_k j}\mathbf{n}_{x_k}\cdot\boldsymbol{\sigma}_j)`$ and free evolutions $`W_j`$ acting on worldline $`j`$. Consequently, backward Heisenberg propagation of any effect supported on a bounded spacetime region $`A`$ (intersecting a finite worldline set $`J_A`$) through the conditional product unitaries alone preserves its worldline support $`J_A`$: local trace-preserving interventions on any spacelike region $`B`$ (which meets a disjoint worldline set $`J_B\cap J_A=\emptyset`$, since no timelike worldline can intersect two spacelike regions) map the identity on $`J_B`$ to the identity in the Heisenberg picture and drop out identically before averaging. Bounded past lightcones back to the initial slice contain only finitely many retained events almost surely by local finiteness and bounded diamond radius. Averaging over the experiment-independent distribution of $`(\{x_k\},\{\mathbf{n}_{x_k}\},\{\xi_{x_k}\})`$ therefore leaves Alice's joint outcome statistics in $`A`$ identically independent of all interventions in spacelike regions $`B`$, even when the initial state is entangled and thinning correlates spacelike event counts. Making a collective collapse label instantly accessible to a local experimenter would break this independence.

## Context and sources

The ordering problem comes from Muciño et al. (2608.26474). I specialize the geometry to diamonds tied to a timelike medium and combine the exact exclusion measure with a channel-level proof that allows joint effects of multiple events.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819) · [arXiv 2608.26474](https://arxiv.org/abs/2608.26474)


With adaptive classical communication, propagate the classical registers backwards too. This can enlarge support only along past causal paths. In the conditioned representation every gate outside that causal past sums to a trace-preserving operation and disappears in reverse topological order. Thus spacelike choices still drop out. The geometry is external to the experiment.

## Additional analysis for the revision

### A density of genuinely noncommuting pairs

The reviewer's example is stable under small perturbations. A time separation of $`3a`$ and a spatial separation of $`5a/2`$ give timelike centers and no common active spin because the two open spatial balls of radius $`a`$ are disjoint. Such pairs commute with probability one.

Conversely fix a lattice spacing $`h<a/\sqrt d`$. Consider ordered pairs with displacement $`(t,z)`$ satisfying $`3a<t<4a`$ and $`\|z\|<a/2`$. A nearest lattice point to the first center is within $`\sqrt d\,h/2<a/2`$, hence strictly inside both spatial balls. Both weights are positive there. The squared normalized Hilbert–Schmidt norm of the generator commutator on the union of sites is

```math
2^{-m}\operatorname{Tr}([Q_x,Q_y]^\dagger[Q_x,Q_y])=4\|\mathbf n_x\times\mathbf n_y\|^2\sum_{j=1}^m(w_{xj}w_{yj})^2.
```

This follows from orthogonality of different Pauli strings. Its conditional mean over the marks is $`8\sum_j(w_{xj}w_{yj})^2/3`$. The zero set has probability zero. With free rotations, each common site separately still has a cross product with continuous independent axes. The formula with a single cross product applies before those rotations.

For two inserted centers in that displacement range there is no mutual conflict. Each exclusion neighborhood has time extent less than $`a`$ on either side, so these neighborhoods are disjoint. The two-point Poisson insertion formula, or conditioning on one candidate in each of two infinitesimal disjoint cells, gives joint survival probability $`e^{-2\lambda W_d}`$. Integrating over the displayed displacement set gives the following intensity per unit spacetime volume of first centers, counting ordered pairs in this set:

```math
\lambda^2 e^{-2\lambda W_d}\,a V_d(a/2)^d>0.
```

Counts in translated unit boxes depend only on candidates in bounded enlargements. Partition the boxes into finitely many sublattices with disjoint enlargements and apply the independent strong law on each. This proves the same asymptotic pair density. The commutator statement concerns observables. Special input states can still be insensitive to the order.

## References

- https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819
- https://arxiv.org/abs/2608.26474
