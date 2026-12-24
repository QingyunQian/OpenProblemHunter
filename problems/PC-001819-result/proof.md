# Exact survival intensity and operational causality for a diamond-smeared collapse process

A specified covariant medium model with Poisson candidates, simultaneous conflict deletion and a nonprojective collapse law.

In 3+1 dimensions diamonds of half-duration $`a`$ retain intensity $`\lambda e^{-7\lambda V_3 a^4}`$, with $`V_3`$ the unit-ball volume. The surviving order is consistent. For additive spin smearing, ordinary averaged measurements cannot signal across spacelike regions even with initially entangled spins.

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

Choose comoving spin worldlines on a rest lattice of spacing below $`a/\sqrt d`$, with no intersite propagation. At the central rest slice of each retained event use a real smooth radial weight positive inside radius $`a`$ and zero outside. Thus actual operation support is contained in the assigned diamond. The weight can be obtained by integrating a positive interior spacetime bump down each comoving line. Use $`Q_x=\sum_j w_{xj} Z_j`$ on the finitely many affected spins. With finite $`s>0`$ the selective Born instrument has Kraus density

```math
K_z=(2\pi s^2)^{-1/4}\exp[-(z-Q_x)^2/(4s^2)].
```

It reduces superpositions of distinct weighted magnetizations. A label is not an externally readable meter at the center. Smearing regions with wholly spacelike separation have disjoint line sets because points of one timelike line cannot be spacelike. The lattice, velocity and events transform together.

Integrating over $`z`$ multiplies each $`Q_x`$ matrix element of eigenvalue difference $`b`$ by $`e^{-b^2/(8s^2)}`$. This equals averaging conjugation by $`\exp(-i\xi Q_x)`$ with independent centered Gaussian $`\xi`$ of variance $`1/(4s^2)`$. For each realization this is a product over lines, even though the random angle is shared. This is a representation of the nonselective channel only.

Allow ordinary point instruments on individual lines, local ancillas and feedforward along causal paths, with no access to collapse labels. Start on any finite initial slice with arbitrary correlations. Condition on the entire retained geometry and on all these auxiliary Gaussian angles, which are independent of experimental choices. Propagating a later effect backwards through the conditional product unitaries cannot enlarge its line support. Summing uncontrolled local instrument outcomes gives the identity in the dual on unrelated factors. Thus only interventions in its causal past can affect it. The same argument on a joint outcome register works for a region of measurements. Bounded past cones back to the initial slice involve only finitely many relevant events by local finiteness and bounded smearing. Finally average over the shared random variables. This proves operational independence even though thinning itself correlates spacelike event counts. Making a collective label available instantly to a local experimenter would change the model.

## Context and sources

The ordering problem comes from Muciño et al. (2608.26474). I specialize the geometry to diamonds tied to a timelike medium and combine the exact exclusion measure with a channel-level proof that allows joint effects of multiple events.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819) · [arXiv 2608.26474](https://arxiv.org/abs/2608.26474)
