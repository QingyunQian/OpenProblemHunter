# Streak encounters and the two high-order ESS plateaus

## A negative test of the proposed dominance criterion

In this strongly active flow, the answer to the conjunction in the question is **no**. In intervals with the reported near-1.5 behavior, for every tested order from five through eight, the endpoint share is below half even for the entire high-vorticity set. Allowing an encounter anywhere on the sampled path still gives a minority share for the localized elongated mask. Encounters with *any* intense vorticity along the path can dominate. The difference matters for interpreting this test.

### Measurement

I integrated the projected equation of the question in a periodic square of side 12.8, with
\[
(\alpha,\lambda,\beta,\Gamma_0,\Gamma_2)=(-6,3.5,0.5,0.045,0.045^3).
\]
The two-component Fourier solver keeps the disk of radius 79.75 in integer wave numbers on a \(320^2\) mesh, so even the cubic product is dealiased. It integrates the linear part exactly and uses a three-step Adams–Bashforth formula on the transformed nonlinear term (initial nonlinear history repeated at startup). The projected advection is evaluated in rotational form, \(\lambda\omega(u_y,-u_x)\). Eight short continuations of one established turbulent run start at times \(4,6,\ldots,18\). Each runs for 0.48 with step 0.0005. The space and restart averaged squared speed and squared vorticity are 9.82 and 129. A sample is a pair of space-time points, **without cutting or re-evolving the flow at a mask boundary**.

* Spatial samples use every grid point, both coordinate directions and the perpendicular velocity component, at relative times 0, 0.16, 0.32 and 0.48. Each separation has \(8\cdot4\cdot2\cdot320^2\) observations.
* Temporal samples use 4096 initially uniform particles per continuation, second-order predictor-corrector advection at every step and periodic bilinear interpolation. At each lag \(j\) in units of 0.008, all \(61-j\) starting times are used. Both component powers are pooled, dividing the question's sum by two. This constant disappears from ratios and log slopes.
* At each sampled instant put \(z=|\omega|/\mathrm{rms}(\omega)\). Measure local elongation by the coherence \(c=(\lambda_1-\lambda_2)/(\lambda_1+\lambda_2)\) of the two eigenvalues in decreasing order of the box mean of \(\nabla\omega\nabla\omega^\top\) on an \(11\times11\) square, with centered differences. Set coherence to zero if the trace vanishes. A long narrow band has predominantly one gradient direction even when the gradient reverses across its axis. The primary mask A uses \(z\ge1.5\) and \(c>0.6\), i.e. eigenvalue ratio above four. B drops the geometric requirement. C lowers A's intensity cutoff to 1. Area fractions are 2.96%, 7.51% and 6.55%. This criterion measures local anisotropy, not global connected-component length.
* An endpoint hit means either endpoint belongs to the mask. A path hit includes endpoints and every intervening grid site along the spatial segment or every intervening 0.008 sample of the particle path. The particle mask is read at the nearest periodic grid site. Shorter sub-sample visits can be missed.

### Test and decomposition

For each separation let \(D\) be the absolute increment and \(H\) a hit. With \(q=P(H)\), measure
\[
S_p^+=E[D^p|H],\quad S_p^-=E[D^p|H^c],\quad
S_p=qS_p^+ +(1-q)S_p^-,\qquad
f_p=\frac{qS_p^+}{S_p}.
\]
Dominance over the complement requires \(f_p>1/2\). An enlarged conditional moment alone is insufficient. Since the integrand is nonnegative, any subset of B's endpoint hits has share bounded above by B's. This covers arbitrary additional shape, sign and persistence cuts on intense endpoints.

I fit unweighted least squares slopes of \(\log S_p\) against \(\log S_2\), using each class's own moments for conditional slopes. To locate the reported effect I scanned contiguous four-lag windows of the **unconditional** moments and then examined the upper ranges \(r=0.88,1.04,1.28,1.6,2,2.4\) and \(\tau=0.192,0.224,0.256,0.288,0.32,0.36\). The selection is exploratory. The [output](check.txt) includes the entire scan and shorter-lag controls. Temporal saturation is less robust than spatial saturation, with the last two four-lag eighth-order slopes 1.41 and 1.83. The selected ranges test the mechanism where a plateau is observed, without establishing asymptotic exponents.

| Samples | mean coverage | mean \(f_5,f_8\) | ESS orders 5, 6, 7, 8 |
|---|---:|---|---|
| Space, all | 1 | 1, 1 | 1.470, 1.519, 1.539, 1.536 |
| A endpoint | .060 | .050, .045 | 1.577, 1.648, 1.679, 1.676 |
| No A endpoint | .940 | .950, .955 | 1.463, 1.511, 1.530, 1.526 |
| A path | .293 | .295, .283 | 1.633, 1.714, 1.750, 1.747 |
| No A path | .707 | .705, .717 | 1.457, 1.506, 1.528, 1.530 |
| B path | .491 | .727, .797 | 1.354, 1.343, 1.292, 1.208 |
| No B path | .509 | .273, .203 | 1.777, 1.950, 2.100, 2.232 |
| Time, all | 1 | 1, 1 | 1.522, 1.547, 1.524, 1.467 |
| A endpoint | .058 | .058, .053 | 1.596, 1.667, 1.717, 1.770 |
| No A endpoint | .942 | .942, .947 | 1.517, 1.538, 1.513, 1.451 |
| A path | .335 | .326, .312 | 1.841, 1.997, 2.111, 2.192 |
| No A path | .665 | .674, .688 | 1.460, 1.457, 1.403, 1.310 |
| B path | .517 | .681, .746 | 1.349, 1.260, 1.106, .904 |
| No B path | .483 | .319, .254 | 1.734, 1.851, 1.928, 1.976 |

Coverage and share means give equal weight to the six lags. For orders 5–8 across **all** these lags, B endpoint shares never exceed .291 spatially or .405 temporally. A path shares never exceed .395 in either case. Lowering the intensity threshold with the shape test retained (C) gives mean path shares for orders 5 and 8 of .484 and .459 spatially and .496 and .455 temporally. Some longer segments now exceed half, with correspondingly large coverage. The endpoint shares for C are always below .114.

### What saturates

Endpoint misses retain the near-1.5 ratios in both measurements. A path misses retain them particularly well in space. Conversely the broader B path hits dominate but their *conditional* ESS curves fall at large order. There is a precise reason an event class that carries most of a moment need not have its exponent. Writing \(x=\log S_2\), the local slope obeys
\[
\frac{d\log S_p}{dx}
=f_p\frac{d\log(q S_p^+)}{dx}+(1-f_p)\frac{d\log((1-q) S_p^-)}{dx}.
\]
Thus variations in the probability of encountering an intense region can contribute substantially. The fitted slopes of \(\log(qS_8^+)\) against \(x\) for B path hits are 1.350 in space and 1.449 in time. The corresponding *conditional* values are 1.208 and 0.904. The local identity should not be applied by multiplying window averages.

Deleting one restart at a time gives mean eighth-order A path shares .278–.289 and .294–.323, and A endpoint-miss eighth-order slopes 1.490–1.560 and 1.353–1.592. These are sensitivity ranges, not independent-sample confidence intervals. Shifting the fit ranges down to .72–2 and .168–.32 changes the unconditional eighth-order ratios to 1.509 and 1.310. A's endpoint shares remain .046 and .053. Extending fits deep into the smaller-scale crossover loses the reported plateau.

This is an operational counterexample to exclusive streak dominance. It points to the importance of encounters with intense vorticity more generally, including portions lacking local elongation. The statistics cannot rule out nonlocal effects of streaks on the rest of the flow or isolate a dynamical cause by intervention. The test is at one activity, one resolution and finite orders, with overlapping samples in a finite box. It makes no extrapolation to arbitrary thresholds or infinite order.
