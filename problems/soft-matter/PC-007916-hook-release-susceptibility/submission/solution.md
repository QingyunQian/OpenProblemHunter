# PC-7916 · A stress-window sum rule for rotational arrest by end hooks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Why S-shaped rods depart from convex-particle shear-thickening scaling](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

**Partial result**

Stress-independent geometrical blocking in the clock of accumulated strain cannot change the stationary logarithmic slope in a renewal model. A force-activated population of retained hooks can. The integrated inverse-slope deficit measures the change in mean blocker count, and a specified activation law gives a density and stress dependent broadening with no refit of the yield fraction.

This is a conditional particle-kinetic explanation with an independently testable count law. Direct hook statistics, stress-dependent contact lifetimes and a quantitative fit to the experimental curves remain open.

## What a geometrical explanation has to change

In Brown et al. the aspect-nine straight and hooked rods have nearly equal yield fractions, 0.35 and 0.34. The hooks are about 23 micrometres long, comparable with a transverse rod dimension around 21 micrometres. They permit retention of a crossing rod after the load direction changes. The proposed counted event is a crossing whose removal at fixed neighbors requires reversing a rotation or separating before sliding, beyond ordinary compressive contact. Count simultaneous obstructions of a local strain-producing rearrangement, grouping two contacts of one retaining pair as one event.

Use $x=\phi/\phi_c$ with the independently measured yield fraction and let $e_0(x,\tau)=\partial_{\log\tau}\log\dot\gamma_0$ be the matched convex reference. The published inverse slope is in this convention. At controlled stress suppose a small rearranging region can contribute the reference strain rate when unblocked and is arrested otherwise. For statistically equivalent regions in parallel at common stress with no preferential rate weighting, the macroscopic strain rate is $\dot\gamma_0 P_0$, where $P_0$ is the unblocked probability. Generally
$$
e_0-e_h=-\partial_{\log\tau}\log P_0 .
$$
Thus a reduced, but stress-independent, unblocked fraction cannot account for the difference. This also holds if all configuration transition rates are multiplied by the same stress-dependent clock factor since that factor leaves their stationary ratios unchanged.

## Dynamic prediction and a check without a fitted stress scale

Model obstruction births as Poisson at rate $b$ per region and each release at rate $d$. Stationary detailed balance of the count gives $P_n/P_{n-1}=b/(nd)$, so $P_0=e^{-m}$ with $m=b/d$. The same void law holds for a Poisson stream with independent holding times by thinning arrivals by their survival probability, with $m=b$ times the mean holding time. Use a common external clock that keeps running while an individual region is blocked. At fixed $x$,
$$
m(\tau_2)-m(\tau_1)
=\int_{\tau_1}^{\tau_2}(e_0-e_h)d\log\tau
=\log\frac{\dot\gamma_0(\tau_2)\dot\gamma_h(\tau_1)}
{\dot\gamma_0(\tau_1)\dot\gamma_h(\tau_2)}.
$$
This is directly comparable with image counts, including for a slope fitted by endpoint secants. For illustration a deficit 0.30 over a stress decade needs 0.691 additional mean obstructions and a factor about two loss of mobile fraction. Correlated retention can be tested by replacing $m$ with the measured $-\log P_0$.

## One release law and the density interval

Let the collision opportunity per rearranging region be $m_* x$ (partner density at fixed encounter volume). Let a crossing pin when its normal force, proportional to $\tau$ times an effective contact area, exceeds a release threshold with log-logistic distribution. For fixed mean residence in collision-clock units this gives $m=m_*x f$, $f=(1+(\tau_*/\tau)^p)^{-1}$. Then
$$
\frac{d\log\tau}{d\log\dot\gamma}=
\left[e_0-pm_*x f(1-f)\right]^{-1}
$$
on the increasing branch. At fixed stress the effect disappears with dilution. At fixed density the deficit peaks at $\tau_*$ with height $pm_*x/4$, and its total area in log stress is $m_*x$. Thus width and height cannot be tuned independently once counts fix $m_*$.

For the convex near-jamming approximation $e_0=C(1-x)^\xi$, use the source's fixed-endpoint exponent around 0.74 only on the fitted range above 0.8. The low-density edge for a specified small positive inverse slope $e_c$ at maximum deficit solves $C(1-x)^\xi=e_c+pm_*x/4$. The left side decreases and the right increases, shifting this edge toward smaller $x$ relative to the straight case. A nonpositive denominator signals loss of a monotone branch, not a prediction of a stable negative-slope flow. The model concerns the thickening window and does not identify that loss with a zero-shear yield stress. A decisive comparison would use the actual hooked fractions in Fig. 5, matched $x$ for straight rods, and the same stress windows before examining the count sum rule.

## Prior work on this problem

None

## Sources

[Official statement for PC-7916](https://openrsi.foundation/openrsi-physics/commons/p/PC-007916/)

- [Brown et al., Figs. 1, 5, 6 and fixed-critical-fraction fit](https://arxiv.org/pdf/1106.6093)
