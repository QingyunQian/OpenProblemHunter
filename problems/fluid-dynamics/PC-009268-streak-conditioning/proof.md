# PC-9268 · Endpoint rarity and path dominance at large separations in restarted active turbulence

**Partial result.** The spatial result is a finite-sample conditional decomposition. I withdraw the conclusion about temporal plateau conditioning. These trajectories do not establish a stable time plateau or identify its mechanism.

Following the review the range extends to half the box, with a separate longitudinal measurement for comparison to Kiran et al. and eight extended tracer continuations.

## Measurement

I integrated the projected equation of the question in a periodic square of side 12.8, with
\[
(\alpha,\lambda,\beta,\Gamma_0,\Gamma_2)=(-6,3.5,0.5,0.045,0.045^3).
\]
The two-component Fourier solver keeps the disk of radius 79.75 in integer wave numbers on a \(320^2\) mesh, so even the cubic product is dealiased. It integrates the linear part exactly and uses a three-step Adams–Bashforth formula on the transformed nonlinear term (initial nonlinear history repeated at startup). The projected advection is evaluated in rotational form, \(\lambda\omega(u_y,-u_x)\). Eight continuations of one established turbulent run start at times \(4,6,\ldots,18\). Each runs for 1.60 with step 0.0005. The space and restart averaged squared speed and squared vorticity are 9.78 and 130.55. A sample is a pair of space-time points, **without cutting or re-evolving the flow at a mask boundary**.

* Spatial samples use every grid point, both coordinate directions and both longitudinal and transverse components separately, at relative times 0, 0.16, 0.32 and 0.48. Each separation has \(8\cdot4\cdot2\cdot320^2\) observations.
* Temporal samples use 4096 initially uniform particles per continuation, second-order predictor-corrector advection at every step and periodic bilinear interpolation. At each lag \(j\) in units of 0.008, all \(201-j\) starting times are used. Both component powers are pooled, dividing the question's sum by two. This constant disappears from ratios and log slopes.
* At each sampled instant put \(z=|\omega|/\mathrm{rms}(\omega)\). Measure local elongation by the coherence \(c=(\lambda_1-\lambda_2)/(\lambda_1+\lambda_2)\) of the two eigenvalues in decreasing order of the box mean of \(\nabla\omega\nabla\omega^\top\) on an \(11\times11\) square, with centered differences. Set coherence to zero if the trace vanishes. A long narrow band has predominantly one gradient direction even when the gradient reverses across its axis. The primary mask A uses \(z\ge1.5\) and \(c>0.6\), i.e. eigenvalue ratio above four. B drops the geometric requirement. C lowers A's intensity cutoff to 1. Area fractions are 2.97%, 7.53% and 6.57%. This criterion measures local anisotropy, not global connected-component length.
* An endpoint hit means either endpoint belongs to the mask. A path hit includes endpoints and every intervening grid site along the spatial segment or every intervening 0.008 sample of the particle path. The particle mask is read at the nearest periodic grid site. Shorter sub-sample visits can be missed.


## Conditional accounting

For increment magnitude D and hit indicator H the contribution to the p-th absolute moment is \(E[HD^p]/E[D^p]\). In particular its ratio to coverage \(E[H]\) equals \(E[D^p\mid H]/E[D^p]\). Thus a majority share can be explained by geometric coverage without enhancement of the conditional moment. Use the same criterion separately on endpoints and on paths.

|separation|path coverage|transverse path p=5,8|longitudinal path p=5,8|longitudinal endpoint p=5,8|
|---|---|---|---|---|
|2.0|0.360|0.350, 0.340|0.399, 0.401|see table in output|
|4.0|0.571|0.552, 0.552|0.563, 0.541|0.051, 0.046|
|6.4|0.736|0.726, 0.725|0.696, 0.670|0.048, 0.043|

At 6.4 the transverse endpoint shares are 0.044 and 0.042. The former claim about paths changes at the larger separations. For both components the large-separation path share exceeds half but falls below coverage. In particular, an argument based solely on majority share would confuse event frequency with enhancement. This test uses sampled line segments, not actual histories of vortex formation.

For each window fit log moment against log second moment. Over separations 2–6.4 the transverse slopes for orders 5–8 are 1.480, 1.536, 1.563, 1.570. Longitudinal slopes are 1.971, 2.175, 2.337, 2.463. The latter do not supply a common plateau as in [Kiran et al., Fig. 1](https://arxiv.org/abs/2408.06950). The spatial shares above apply whether or not such a plateau exists.

## Time diagnostic before conditioning

For lags 0.192–1 the four pooled slopes are 1.647, 1.738, 1.791, 1.815. The order-eight slope over four adjacent lags changes from 1.433 at 0.192–0.288 to 2.163 at 0.44–0.56, 1.677 at 0.64–0.76 and 2.117 at 0.88–1. The condition for comparing a stable plateau with Fig. 3 is unmet. The automatic conditional time outputs are exploratory only. Restarts share one parent simulation, overlapping increments are correlated, and the largest lags have fewer starting times.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009268/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14054#issuecomment-8208954132) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/624e87f599e2fdba8340aa22bcc4b74075198bb6/problems/fluid-dynamics/PC-009268-streak-conditioning) · [Sources and checks](README.md)
