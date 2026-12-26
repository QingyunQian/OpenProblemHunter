# An all-domain test for scalar-preserving averaging

There are two distinct comparisons. A perturbative gauge change can have an arbitrary first-order time generator if one uses a fixed gauge-invariant completion, a fixed background clock and the same physical events. Recutting the matter world tube at different events is more restrictive. For a first-order physical proper-time displacement $`T`$ about a homogeneous slice the necessary and sufficient condition, in the common clock convention below, is

```math
\dot S^0(t)\,T(X)=0
```

at each matter label $`X`$. A vanishing background derivative makes this a degenerate test. For finite physical shifts there is also a volume-ratio test. We give the general criterion including that case.

## Pull everything back to matter labels

Use embeddings $`e,\tilde e`$ of the same matter-label space into the two cuts of the world tube. Each worldline intersects each cut once in the region of interest. A label domain $`D`$ represents $`e(D)`$ and $`\tilde e(D)`$, with any spatial relabeling applied also to the domain. Write

```math
\mu=d\mathrm{vol}_{e^*g},\quad
\tilde\mu=d\mathrm{vol}_{\tilde e^*\tilde g}=J\mu,\quad J>0 .
```

For example in coordinates $`\mu=\sqrt{\det(g_{\alpha\beta}(e)\partial_i e^\alpha\partial_j e^\beta)}\,d^3X`$. This formula includes tilt and the spatial Jacobian. A spacetime Jacobian alone cannot replace the induced density.

Let $`F,\tilde F`$ be the two scalar values in these labels, **including** the background at the corresponding clock reading. At a fixed background time $`F=S^0(t)+\delta S^*`$, so $`\int_D F\mu/\int_D\mu`$ is exactly the normalized prescription of [Eq. (5.2)](https://arxiv.org/pdf/2310.19451). A spatially varying background time on a new cut must be evaluated locally under the integral, or equivalently its variation must be included in the perturbation about the old time.

For arbitrary finite domains, equality of the two normalized means is equivalent to

```math
\tilde F=F,\qquad
(F(X)-F(Y))(J(X)-J(Y))=0\quad\text{for all }X,Y .
```

For measurable data read this at Lebesgue points almost everywhere. Necessity of the first condition follows by shrinking balls. For the second, take the union of two small balls at $`X,Y`$ with comparable positive masses. On cross-multiplication the two-cell numerator is the product of the masses times the displayed two differences. Divide by the mass product and shrink. Connected domains suffice for regular data by joining the balls by a tube of negligible volume. Conversely the two differences integrate to zero on $`D\times D`$ precisely as needed after cross-multiplication. Thus for a nonconstant scalar $`J`$ must be a spatial constant, possibly dependent on the slice. Even two equal-value points can be compared through a third point of different value. For a constant scalar any positive reweighting works.

The same argument applies coefficient by coefficient to regular expansions through a specified perturbative order. In particular let $`F=S^0+\lambda f`$, $`\tilde F=\tilde S^0+\lambda\tilde f`$ to first order, with leading homogeneous backgrounds and $`J=J_0+\lambda J_1`$. Equality requires equality of the leading backgrounds, and equality of the first-order fields after any first-order clock correction has been included. In addition

```math
(f(X)-f(Y))(J_0(X)-J_0(Y))=0.
```

There is **no condition on $`J_1`$**. Indeed for a first-order common-background comparison,

```math
\frac{\int_D(S^0+\lambda f)(1+\lambda j)\,\mu_0}
{\int_D(1+\lambda j)\,\mu_0}
=S^0+\lambda\frac{\int_D f\,\mu_0}{\int_D\mu_0}+O(\lambda^2).
```

This is why an exact volume restriction on an inhomogeneous scalar should not be imposed on the first-order volume perturbation.

## Gauge changes and actual changes of slicing

1. **Change of description.** Under a passive diffeomorphism represented by $`\Phi`$, use $`\tilde e=\Phi\circ e`$ and push all spacetime fields forward, including the clock. The pulled-back scalar and measure coincide, the image domain is $`\Phi(e(D))`$, and $`J=1`$. A homogeneous relabeling of clock time changes the function representing the background by composition with the inverse relabeling. At matched times its value stays fixed. A change in the fitted background is outside this comparison.

   In perturbation theory use the active sign $`\delta S\mapsto\delta S+\dot S^0 \alpha`$ for a scalar time generator $`\alpha`$ and spatial generator $`L^i`$ (a gradient for scalar perturbations). With a fixed Bardeen clock compensator $`C\mapsto C+\alpha`$, the same completion $`\delta S^*=\delta S-\dot S^0 C`$ is invariant. Here $`\alpha`$ and $`C`$ denote first-order coefficients. For example on a cosmic-time FLRW background, at fixed coordinate embedding the metric perturbation of the three-density changes by $`(3H\alpha+D_iL^i)\mu_0`$ in this convention. This follows from half the spatial trace of $`\mathcal L_\xi g^0`$. Moving the embedding inversely cancels the corresponding pullback change. In either calculation the first-order density variation drops out of the normalized perturbative mean. A first-order change of the coordinate boundary also affects the integral of the first-order perturbation only at second order, and affects the homogeneous numerator and denominator proportionally. This cancellation does not license keeping a finite coordinate box fixed when it denotes other matter.

2. **Change of sampled events.** With the spacetime and physical clock prescription fixed, displace the cut by $`\lambda T(X)`$ along the background matter flow in proper time. Assume small smooth displacements so the new cut is spacelike. At matched labels the perturbation already carries one power of $`\lambda`$, so its argument shift is second order. The scalar sampled on the new cut is

```math
\tilde F=S^0(t)+\lambda\big(f(t,X)+\dot S^0(t)T(X)\big)+O(\lambda^2).
```

The first-order mean difference is $`\lambda\dot S^0\langle T\rangle_{D,0}`$. Arbitrary domains give the pointwise test at the beginning. For comparison against a separately specified uniform shift $`T_0`$ on the reference side, the relative displacement is $`T-T_0`$. A genuine homogeneous displacement at a fixed clock reading is observable if $`\dot S^0\ne0`$. Applying a gauge compensator to erase a physical shift would change the comparison back to a common reference slicing.

For a finite physical re-cut, the exact criterion requires equal sampled scalar values on each worldline and, if they vary over space, a common multiplicative volume change. If only a first-order scalar is available one uses the truncated criterion with $`J_0`$ above. Strict monotonicity along worldlines forbids changing their sampled events. Without monotonicity equal-value returns or a conserved scalar can permit changes, subject to the appropriate volume test. For a set of scalars intersect the individual conditions. In particular preserving a matter density with $`\dot\rho^0=-3H\rho^0\ne0`$ for expanding dust eliminates relative first-order time displacements even though gauge generators for the Bardeen description remain unrestricted. Inhomogeneity by itself does not supply a unique physical clock.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
