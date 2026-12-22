# PC-14136 | A radiatively controlled scalar completion over a finite dilution interval

Here is a microscopic **matter QFT** answer. The light field is a compact Goldstone coordinate. It need not be a string axion. The price is a very weak, isolated scalar sector, a specific breaking tensor and a small superrenormalizable input. I specify the matching assumption because generic symmetry violation at the Planck scale would invalidate the construction. The hierarchy is radiatively stable within the model; its absolute size is an input.

## Microscopic degrees of freedom

Take two real canonical doublets $(s,p)$ and $(b,c)$ with the renormalizable potential
$$
 U=\frac g4[(s^2+p^2-v^2)^2+(b^2+c^2-v^2)^2]
 +\frac{M_c^2}{2}c^2-tb+\kappa H,\qquad
 H=(b-s)^3-6(b-s)c^2 .
$$
Take $g>0$, $v$ chosen for physical radius $f$, $M_c^2=4gf^2$, $t=g^2f^3$, and $\kappa=m^2/f>0$. The quartics bound the potential. Work on the $b>0$ branch selected by the small tilt. The tilt energy splitting dominates $\kappa f^3$ for the numbers below. The two reflections of $p$ and $c$ separately are exact. With zero $\kappa$ there is an exact first-circle symmetry; no additive breaking independent of $\kappa$ is possible. At zero tilt and pinning the sectors have exchange symmetry.

Use this polynomial as the microscopic matching condition, for example with a common Euclidean momentum cutoff $L=2f$ and common mass subtraction for the doublets. The distinction between $v$ and $f$ includes a common quadratically sensitive shift of order $L^2/(16\pi^2)$ in the squared radius, compatible with $v$ of order $f$. The cutoff is far above all particle thresholds. The choice of tensor is a boundary condition on the soft coupling. In spurion language take one symmetric traceless rank-three source in the free four-scalar theory. Its orientation is the real part of $(b-s+i\sqrt2 c)^3$; the two real linear forms are orthogonal with the same length. This realizes the correlated harmonic coefficients through a single Cartesian interaction. We do not assume independent instantons with three accidentally related amplitudes.

## Matching and the dangerous term

At zeroth order put $(s,p)=f(\cos\theta,\sin\theta)$, $b=f$, $c=0$ up to the small tilt. The physical coordinate is $\phi=f\theta$. With $x=1-\cos\theta$ the leading breaking energy is $\kappa f^3 x^3=m^2f^2 x^3$. The radial masses squared are $M^2=2gf^2$. Moving a radial field costs this stiffness and is driven by a force $O(\kappa f^2 x^2)$, so the energy correction is $O(\kappa^2 f^4 x^4/M^2)$. The $c=0$ extremum is exact and its positive curvature is perturbed by only $O(\kappa f)$. A fractional displacement $\delta=(\langle b\rangle-f)/f$ replaces $x^3$ by $(x+\delta)^3$, giving $3\delta x^2+3\delta^2 x$ after vacuum subtraction. Classically $\delta=g/2+O(g^2)$.

An isolated $(b-s)^3$ would give a tadpole of relative size $L^2/(16\pi^2 f^2)$ in the coefficient of $x$, fatal near the minimum. Here the Cartesian Laplacian of $H$ vanishes. To check the cancellation including thresholds, define
$$
 R=-\frac{M^2}{16\pi^2 f^2}\log(1+L^2/M^2),\qquad
 P=-\frac{M_c^2}{16\pi^2 f^2}\log(1+L^2/M_c^2).
$$
These are coincident free propagators minus the massless propagator, divided by $f^2$, obtained by the radial four-momentum integral. At zero tilt the subtracted variances of $b,s,c$ are $R,R\cos^2\theta,P$. A single contraction in the breaking vertex, in units $\kappa f^3$, gives
$$
 3x[R(1+\cos^2\theta)-2P]
 =6(R-P)x-6R x^2+3R x^3 .
$$
The common quadratic divergence cancels before choosing $L/f$. This calculation also includes the light angular mode. A Goldstone-only loop extrapolated above the radial threshold would miss the cancellation.

The displacement must be matched too. At one loop the radial stationarity equation divided by the radius contains $g(3G_M+G_{\rm tangent})$, where $G$ denotes the unsubtracted coincident propagator. The second tangent is pinned and the first is massless. Subtracting the equations gives $2\delta=g-P$ to leading order in small $g$ and the loop expansion, using physical common-radius renormalization. This difference has no common power divergence. Consequently the lower coefficients from both effects are small. Angle-independent kinetic renormalization at $\kappa=0$ is absorbed in $f$. Angle-dependent tree corrections carry the tiny ratio $\kappa f/M^2$ or extra derivatives over $M$.

## Stability and sizes

At first order in $\kappa$ the effective potential is the expectation of one cubic insertion in the unbroken first-circle theory at fixed orientation. Rotating that theory back shows the angular dependence has harmonics at most three and is even. In the free, degenerate short-distance limit all self-contractions of that insertion vanish by tracelessness. Further hard corrections require a quartic vertex, a mass splitting or a tilt. Power counting at $L/f=2$ gives corrections of order $g$ times loop factors and logarithms. In particular additional tadpoles with quartic insertions can cost $g L^2/(16\pi^2)^2$ in a dimension-two contraction, which is harmless here. Common mass shifts are fixed by the physical radius. In the difference of the two radii the exchange symmetry requires pinning or tilt as well, compensating division by the radial stiffness. Soft momenta of order $M$ contribute variances of order $M^2/(16\pi^2)$. Below $M$ the angular derivative expansion is weak and infrared mass-dependent vacuum terms begin at order the light mass to the fourth power up to logarithms. Higher breaking insertions in heavy-field matching are suppressed at least by $\kappa f/M^2$. Thus at fixed finite dilution interval one can reduce $g$ while keeping $m^2/f^2\ll g^2\ll1$. There is no requirement of an exactly sextic asymptote at zero amplitude.

For a concrete benchmark use $m=10^{-27}$ eV, $f=0.2\,M_{\rm Pl,red}$ and $g=10^{-30}$. Then $M\simeq6.9\,10^{11}$ eV, $\kappa\simeq2.05\,10^{-81}$ eV and the potential scale is $0.237$ eV$^4$. Small $\kappa$ restores a continuous symmetry as it vanishes; small $g$ approaches free matter with the correlated pinning and tilt. Assume no hot population of these fields and negligible portal couplings. The [reproducible check](check.py) finds linear and quadratic contraction coefficients $5.20\,10^{-30}$ and $5.30\,10^{-30}$. Even budgeting $10^4g$ in **each** coefficient as a sensitivity test gives fractional potential error below $4.1\,10^{-10}$ at all turning amplitudes $10^{-4}\le|\theta|\le\pi$. This allowance is a sensitivity test, not an all-orders numerical bound. The explicit contraction gives $2.08\,10^{-13}$ at the lower endpoint.

In the small-angle rapid-oscillation regime the sextic virial relation gives $w=1/2$, $\rho\propto a^{-9/2}$ and amplitude $\propto a^{-3/4}$. Starting at amplitude $0.1$, the quoted window allows a scale-factor increase $10^4$ in this approximation. During a zero crossing compare the correction to the **turning energy**; throughout the orbit each lower monomial is bounded by its turning value. Equivalently the difference of its values at turning and at a fraction $y$ of the turning amplitude carries $1-y^{2j}$, bounded by $1-y^6$ for $j=1,2$. Thus the period and virial integrals are stable too. Eventually a lower power can dominate. The exact cosine shape, not the sextic virial law, should be used at order-one amplitude.

The construction supplies the scalar microscopic ingredients and matching, without predicting the small input or solving the cosmological constant problem. It assumes the stated matter symmetries and breaking pattern at the matching scale, minimal semiclassical gravity and no independent gravity-induced breaking. Generic additional soft tensors or symmetry-violating higher operators are dangerous. This is not a compactification or a UV completion of quantum gravity. For target scales and other microscopic routes see [Type IIB EDE](https://arxiv.org/abs/2303.03414), [string constructions](https://arxiv.org/abs/2209.00011) and [higher-dimensional gauge theory](https://arxiv.org/abs/2205.13777).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
