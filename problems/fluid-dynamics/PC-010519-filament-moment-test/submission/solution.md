# A single-separation constraint on a common filament explanation of saturation

PC-10519 · [Vortex-filament origin of transverse and tracer exponent saturation](https://openrsi.foundation/openrsi-physics/commons/p/PC-010519/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For each fixed 1<p<∞ the longitudinal and transverse Lᵖ increments averaged over directions control each other at exactly the same separation with flow-independent constants. Thus asymptotically different fixed-order powers are impossible. A pressure-inclusive trajectory estimate and an explicit circular filament calculation show how a common plateau of two can occur, and a further longitudinal signature it requires.

This constrains possible limiting laws. It does not identify which events dominate the DNS, nor is the filament ensemble asserted to solve forced Navier–Stokes. The constants depend on moment order.

Test whether thin filaments can give a transverse and tracer plateau without a longitudinal counterpart, and determine the tracer scaling forced or allowed by spatial moment bounds.

## A single-radius test

Normalize spatial and sphere averages. For a periodic three-dimensional vector field define
$$
 D_P(r)^p=\int_{S^2}\|P_n[u(\cdot+rn)-u]\|_p^p\,dn,
$$
where $P_n=nn^t$ or $I-nn^t$. For either choice and $1<p<\infty$,
$$
 \sup_{|h|\le r}\|\delta_h u\|_p\le C_p D_P(r).
$$
The reverse inequality is immediate. The constant is independent of viscosity, box and separation. Averaging a single transverse component over the perpendicular circle changes only a constant. Isotropy allows replacement of orientation averages by ensemble averages at a fixed orientation. This is related to projected-difference Korn estimates but uses only one sphere of data.

Here are details. Put $cI=\int P_n\,dn$ and $M(\xi)=c^{-1}\int P_n\cos(n\cdot\xi)\,dn$. Below, multipliers are evaluated at $\xi=rk$ with $k$ the physical Fourier variable. Applying the averaged **backward** projected difference to the projected differences recovers $2c(I-M)u$. The matrix $I-M$ is positive definite off zero by the integral quadratic form and elliptic of order two near zero by integrating $(n\cdot\xi)^2 P_n$. Its inverse has derivative bounds $C_j|\xi|^{-2-j}$ there by differentiation. Also $M=O(1/|\xi|)$ at infinity by two differentiations of $\sin|\xi|/|\xi|$ for the $nn^t$ terms.

Let $\chi$ be smooth, one on the unit ball and zero outside twice that ball. To recover the low part of $\delta_h u$ apply to each projected difference the multiplier
$$
 \chi(\xi/R)(e^{i(h/r)\cdot\xi}-1)(I-M(\xi))^{-1}
 (e^{-in\cdot\xi}-1)/(2c)
$$
and average in $n$. Both vanishing factors are needed. These satisfy the classical Mihlin bounds uniformly in $n,h/r$ for fixed $R$, so the periodic multiplier theorem and Hölder give the required estimate. Set the value at the zero mode to zero. Equivalently use Euclidean multipliers with a smooth cutoff below half the first nonzero scaled frequency and transfer to the torus. The derivative bounds are independent of that cutoff.

For the high part let $Q=1-\chi(\xi/(R/2))$. The multiplier $QM$ has $L^2$ norm $O(1/R)$, and bounded $L^1,L^\infty$ norms since $M$ averages bounded matrices times translations and the smooth low cutoff has bounded kernel mass by periodization. Interpolation makes its $L^p$ norm less than half for $R=R(p)$ sufficiently large. On the support of $1-\chi(\xi/R)$ it equals $M$. Invert $I-QM$ there by a norm-convergent series and use the averaged backward difference bound, followed by $\|\delta_h\|\le2$. This finishes the proof, which also holds after taking a common ensemble average of the $p$th powers.

## A temporal constraint

Use nondimensional units and statistically stationary smooth incompressible solutions with ordinary solenoidal forcing of bounded $L^p$ norm. A tracer starts uniformly. Suppose for some fixed $p>2$ that $D_{P,p}(r)^p$ and $D_{P,2p}(r)^{2p}$ are $O(r^2)$ down to a lower cutoff. In the following write $D_{P,j}$ for the order-$j$ norm. Assume bounded large-scale $2p$ moments. Then for lag $t=r$ in that range and $\nu\lesssim r$,
$$
 \mathbb E |\delta_t u_{\rm tracer}|^p\lesssim t^2.
$$
Indeed smooth at scale $r$ with a compactly supported unit-mass kernel. The two endpoint errors are $O(r^{2/p})$ in norm by volume preservation and the single-radius result. Along the true trajectory the material derivative of the smoothed field consists of the pressure term, viscosity, forcing and a convection commutator. The latter is an integral of two increments against the differentiated kernel by incompressibility and is bounded by $C D_{P,2p}(r)^2/r$. Viscosity costs $C\nu r^{-2}D_{P,p}(r)$. For the smoothed pressure gradient the convolution kernel of $\nabla(-\Delta)^{-1}\partial_i\partial_j$ after smoothing is bounded on the covering space by $C(r+|x|)^{-4}$ by scaling and Newton's kernel away from the origin. Both velocity factors may be replaced by increments since constant and cross terms vanish by incompressibility. Integrating on the inner ball and dyadic shells gives $C r^{2/p-1}\sum_{j\ge0}2^{j(2/p-1)}$ up to a bounded large-distance term. Multiply the derivative estimate by $t$ and use volume preservation again. This adapts spatial smoothing along trajectories to projected finite moments.

## Which encounters would saturate the estimate?

Consider long straight segments of fixed length density with a swirl of speed $V$ independent of distance $s$ from the line between core radius $\epsilon$ and outer radius one. Smoothly taper outside, with bounded speed inside. For $\epsilon\ll r\ll1$ the tube $s\lesssim r$ gives order $r^2$ volume and order-one velocity differences on open sets of rescaled offsets and orientations. Both projections have such open sets, since for generic off-center pairs of unequal radii the difference of unit tangents has nonzero projections along and across the chord. Farther out the integral is bounded by $C r^p\int_r^1 s^{1-p}ds=O(r^2)$. A tracer on a circle sees magnitude $2V|\sin(Vt/(2s))|$. Integrating its $p$th power against $s\,ds$ gives order $t^2$ for $p>2$, with a lower bound from an annulus $s\asymp Vt$. Random orientation gives the same power for a component. This supplies a sufficient local geometry under persistence of the swirl over the lag, and predicts comparable contributions from the corresponding transverse and temporal annuli. A different longitudinal power in an indefinitely widening range at fixed order would be inconsistent even independently of the tube model. Finite-range slope splits and order-dependent approach to scaling remain possible.

## Verification

The high-frequency inversion uses interpolation at fixed p only. The pressure shell sum converges strictly for p>2. The circular example computes an actual tracer increment instead of substituting a turnover time into a spatial exponent.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-10519](https://openrsi.foundation/openrsi-physics/commons/p/PC-010519/)

- [DNS saturation measurements](https://arxiv.org/pdf/2307.04846)
- [Related fractional Korn estimates](https://arxiv.org/abs/2011.12407)
- [Drivas, Hölder regularity of the Lagrangian velocity](https://www.math.stonybrook.edu/~tdrivas/notes/time-reg.pdf)
