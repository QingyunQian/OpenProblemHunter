# Opposite and parallel null profiles give different answers to compact causal enlargement

Decide whether the stated hypotheses fix the answer, and give a linear-field test for past support in the polynomial algebra.

Both answers occur in the same globally hyperbolic spacetime. Two opposite chiral smearings admit a compact enlargement although the original localization signals. For parallel profiles every compact reassignment fails. A quadratic test suffices to decide past support for each pair of regions.

## Reduction to one-particle localization

Write $`A=\phi(f_1)`$, $`B=\phi(f_2)`$ and $`[A,F]=ia_F I,[B,F]=ib_F I`$ for a linear field $`F`$. The Gaussian channel is averaging conjugation by $`\exp(i t AB)`$ for centered normal $`t`$ of variance $`1/(4\sigma^2)`$, since the measurement overlap at spectral separation $`d`$ is $`\exp(-d^2/(8\sigma^2))`$. On polynomials this is a finite moment calculation. Each $`F`$ becomes $`F-tL_F`$ with $`L_F=a_F B+b_F A`$ because $`A,B`$ commute.

For an admissible pair of regions the ordinary time-slice property puts every output linear field $`F`$ in the input algebra before updating. Equivalently compact test data in the development can be pushed to a neighborhood of a Cauchy surface there using the field equation and a time cutoff. The update has the desired inclusion precisely when every such $`L_F`$ belongs to the real linear field space of the input region modulo the field equation. Sufficiency follows by substitution. Necessity follows by updating $`F^2`$, which adds $`L_F^2/(4\sigma^2)`$. The top degree of the polynomial CCR algebra is symmetric tensor degree by ordering a basis of on-shell smearings, extending a basis for the input subspace. A pure square in its symmetric square requires the vector itself to be there. Likewise fixing the exterior holds automatically for enlargements by locality. Thus this is also a general test independent of examples.

## Profiles on the plane

Use $`u=t-x,v=t+x`$, both increasing to the future. Take small product boxes of half-width below $`1/10`$. A u-profile centered at $`(u_0,v_0)`$ means smearing $`p'(u)q(v)`$ with smooth bumps supported in the box projections, $`p(u_0)\ne0`$ and $`\int q=1`$. Its commutator solution is a nonzero constant times $`p(u)`$ by integration of the massless causal propagator proportional to $`\theta(u)\theta(v)-\theta(-u)\theta(-v)`$. In particular it can be represented with any normalized v bump since the difference is a compact $`\partial_u\partial_v`$ derivative. A v-profile interchanges the roles. Choose supports containing the centers, even when a derivative vanishes at that point.

For the first example put A a u-profile at $`(0,2)`$ and B a v-profile at $`(2,0)`$. Near $`(0,1)`$ one can couple to A but not B and near $`(1,0)`$ to B but not A. The two small witness boxes are mutually spacelike and obey the required past and future exclusions. Indeed the latter field square picks up a nonzero multiple of $`A^2`$, which a Weyl translation in the former box changes by a nonzero shift of A. This is the original signal.

## Why a compact square works

Enlarge to $`K_*=[-3,3]^2`$ in null coordinates. For an output test function with $`a_F\ne0`$ there is an output point with $`u`$ in the A band and $`v>3`$ since it lies outside $`J^-(K_*)`$. Every $`v_0`$ of the B band occurs in the v projection of the input region. Indeed take a past-directed null segment from this point at fixed u down to $`v_0`$, then go to past infinity along constant $`v_0`$. Extend to the future from the output point. The first segment and future extension are in $`J^+(K_*)`$, disjoint from the input. The development condition forces an intersection on the remaining ray. The input is open, so finitely many product boxes there cover the compact B band in v projection. Split the undifferentiated B profile by a smooth partition of unity in v, then differentiate each piece and choose a normalized u bump in its corresponding box. Their fields sum to B. Thus $`a_F\ne0`$ puts B in the input. Interchange u and v for $`b_F\ne0`$. The linear criterion proves the full inclusion.

## Why no compact set works in the second example

Instead use u-profiles for both A at $`(2,0)`$ and B at $`(0,2)`$. Witness boxes around $`(2,-1)`$ and $`(0,3)`$ again realize the original signal. Given any compact assigned set, choose an output box centered at $`(0,T)`$ with $`T`$ so large that the box lies beyond its causal past. Choose $`F`$ there with $`b_F\ne0`$, $`a_F=0`$. Take as input the open slab $`-T-1<t<-T`$ intersected with $`u<1/2`$, increasing $`T`$ further if necessary. It is causally convex and globally hyperbolic. It lies outside the assigned causal future and its development contains the closed output box since every past-directed causal curve crosses the slab at no greater u. Every input field commutes with A's conjugate test localized near $`(2,-4T)`$ **when that test is spacelike to the input**. To make the separation precise, input points have $`u<1/2`$ and $`v=2t-u>-2T-5/2`$. Thus the indicated test box is spacelike to the entire input for large $`T`$. It can have nonzero commutator with A, so the updated $`F^2`$ cannot belong to the input algebra. This argument defeats compact sets of arbitrary position and size.

## Context and sources

The Gaussian update and support question come from 2106.09027. I use the usual on-shell scalar field algebra and time-slice property as in 1504.00586. The point here is the distinction between the two propagation geometries after arbitrary enlargement.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11823) · [arXiv 2106.09027](https://arxiv.org/abs/2106.09027) · [arXiv 1504.00586](https://arxiv.org/abs/1504.00586)
