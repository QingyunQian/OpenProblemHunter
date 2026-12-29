# Tin whisker onset from depinning of existing grain boundaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Answer

The stress dependence alone does not require a thermal cap-creation barrier. I obtain it by **selection of existing boundaries that can depin**. Elastic driving fixes the linear size of the boundary patch required for release. The scarcity of unobstructed *areas* gives the exponential. This alternative retains the shallow-grain mechanism and predicts a different dependence of the fitted stress scale on microstructure and temperature.

I use [Chason et al., Fig. 5 and Eqs. (1)–(7)](https://link.springer.com/content/pdf/10.1007/s11664-014-3379-8.pdf). Their thermal-cycle sample was a $2.5\,\mu{\rm m}$ Sn layer, and their rate includes a correction for the delay to optical visibility. The measured features include hillocks. Their micrographs support motion of an existing boundary below the surface, preserving the top grain's orientation. The relevance of grain-boundary pinning in Sn films is also discussed by [NIST](https://www.nist.gov/programs-projects/lead-free-surface-finishes-electronic-components-tin-whisker-growth). Neither observation measures the obstacle distribution assumed below.

## Why the usual scale is high

Write $\sigma>0$ for compressive magnitude and $P=K\sigma^2/2$ for the elastic energy density released by boundary migration in a favorable orientation pair. For an activated cap the stress parameter obeys
$$
s_{\rm th}^4=\frac{64\pi S\Delta\gamma^3}{3K^2 k_BT}.
$$
Even $S=.01$, $\Delta\gamma=.001\,{\rm J\,m^{-2}}$, $K=2\times10^{-11}\,{\rm Pa}^{-1}$ at 298 K gives 142.06 MPa. A constant local amplification factor would have to exceed about 5.9 even for these parameters, with much larger factors elsewhere. Moreover, for random amplification $F$ the measured curve divided by a common prefactor would be a mixture $\langle\exp(-Xu)\rangle$ with $X=(s_{\rm th}/F)^4$ and $u=\sigma^{-4}$. Its log has second derivative $\operatorname{Var}_u(X)\ge0$, under exponential reweighting. An exact straight line in this plot requires a single effective scale among active sites. Small average stresses plus arbitrary broad heterogeneity do not automatically explain that shape.

A fixed additional volume driving $P_0$ instead gives $\log(J/B)=-s_{\rm th}^4/(\sigma^2+2P_0/K)^2$. The absolute logarithmic slope of this positive barrier with respect to stress becomes $4\sigma^2/(\sigma^2+2P_0/K)$. A large offset makes the barrier much flatter. Below I compare even the most favorable original thermal scale with a fitted offset to the rate data.

## Existing-interface mechanism

Take a subsurface portion of one pre-existing vertical boundary that is attached at the top and locally pinned. Inward bowing converts a columnar grain into one with an oblique lower boundary if neighboring fronts can advance and meet. Assume the controlling step is release of the last resisting segment and that subsequent motion is downhill through the local grain geometry. This is a nucleation model for a favorable subset, not a prediction of post-nucleation whisker length.

At a candidate center let $a$ be the largest radius of a clear circular span on the boundary plane. Approximate its rim by a clamped circle up to a limiting inclination $\theta_d\le\pi/2$. With boundary tension $\gamma_b$, the total normal force exerted along the rim is $2\pi a\gamma_b\sin\theta$. Equating this to $\pi a^2P$ gives the same criterion as a spherical cap with curvature $2\sin\theta/a$. A stable small-deflection cap can persist only up to
$$
a_c=\frac{2\tau}{P}=\frac{4\tau}{K\sigma^2},\qquad \tau=\gamma_b\sin\theta_d .
$$
If $a>a_c$, a freely moving segment cannot remain on the pinned branch. A small $\theta_d$ is a weak anchoring condition at the rim. The final oblique angle after migration is not required to be small. Here $\tau$ is a release force per length, distinct from the excess area energy in thermal nucleation.

Assume approximately independent blocking points on that boundary of areal intensity $\lambda$. The circular-span approximation represents the nearest obstacle distance by an effective clamped radius. It does not assert that an isolated point physically clamps the entire circumference. Random centers sample a planar Poisson process, so the probability of a clear disk of radius $a_c$ is exactly $\exp(-\lambda\pi a_c^2)$. If the available outer radius is $R$ this is multiplied by $\mathbf 1_{a_c\le R}$. Hence
$$
J(\sigma)=B(\sigma)\mathbf 1_{a_c\le R}
\exp[-(s_g/\sigma)^4],\qquad
s_g^4=\frac{16\pi\lambda\tau^2}{K^2}.
$$
The exponent is the mean number of obstacles that must be absent. It is dimensionless without $k_BT$. More generally if the clear region is a scaled shape of area $c a_c^2$, replace $\pi$ by $c$. If two independently situated boundaries must both be released, the exponents add. Sampling gaps on a *line* would instead produce the inverse second power. This is a reason to test two-dimensional boundary geometry specifically.

For clarity about rates, let independent local opportunities arise with intensity $B$ per film area per time, for example from short episodes of boundary mobility as the coating relaxes. Each samples a fresh candidate and its fixed obstacle field. Independent thinning gives the displayed rate, also on the falling-stress branch. Equivalently a fixed population of $N_0$ candidates per area with a small opportunity rate $b$ gives $B=N_0 b$ up to a fractional depletion bounded by $1-e^{-\int b\,dt}$. This second approximation requires low depletion in each accessibility class. Merely differentiating a distribution of static threshold stresses would predict no new events upon unloading. No such differentiation was used. Compression enters through the driving pressure under the surface-release conditions of this experiment. The model is not extrapolated to tension.

## Rate test and length scale

I digitized Fig. 5 from the article. With Poppler at 720 dpi, page 5, crop origin $(3770,610)$ pixels, the axes from 0 to 40 run approximately from 69 to 1397 horizontally and from 1310 to 95 vertically. Twelve approximate centers, including representative points in the overlapping low-rate group, are listed in the script. These are estimates from the red markers only. They are not independent raw measurements. I minimize unweighted squared errors in rate, solving for the positive overall multiplier analytically at every scale. The linear case has $B(\sigma)=B_0\sigma/(24\,{\rm MPa})$. The offset column uses $s_0=\sqrt{2P_0/K}$ for the fitted parameter. Errors are in events per square millimeter per minute.

| Model | fitted scale (MPa) | rate RMS | leave-one-marker-out RMS |
|---|---:|---:|---:|
| clear area, constant $B$ |23.925|.680|1.189|
| clear area, linear $B$ |22.309|.867|1.766|
| line gap, constant $B$ |34.613|1.241|2.824|
| thermal 142 MPa plus constant volume driving |$s_0=73.738$|3.110|9.137|

For the first fit $B=44.61$ in rate units. At 18.95, 23.92 and 29.34 MPa the estimated rates are 3.89, 15.80, 27.79 and the predicted ones 3.51, 16.39, 28.67. Independent coordinate perturbations uniform within $0.15$ MPa and $0.22$ rate units give a 2.5–97.5 percentile scale range of 23.80–24.08 MPa. This checks digitization sensitivity only. The different linear-prefactor estimate from the original authors' approximate 20 MPa is worth noting because the available graph contains overlapping symbols and does not specify the raw fit weights.

For a quantitative realization use $K=2\times10^{-11}\,{\rm Pa^{-1}}$ and $\tau=1\,{\rm mN/m}$. For example $\gamma_b=0.1\,{\rm J/m^2}$ would require $\sin\theta_d=.01$. This is an explicit weak-release hypothesis. The inferred $\lambda=2.61\,\mu{\rm m}^{-2}$ has median nearest-obstacle distance $0.291\,\mu{\rm m}$. The critical radii at 14.5, 20, 24 and 30 MPa are respectively $0.951,0.500,0.347,0.222\,\mu{\rm m}$. Each fits inside a $1.25\,\mu{\rm m}$ radius patch in a sufficiently wide column of the reported thickness. With full $0.1\,{\rm N/m}$ release tension these radii would increase a hundredfold and fail that geometric test. The mechanism thus specifies *which* boundaries could carry the observed signal. A generic strongly anchored high-energy boundary cannot.

The independent finite-patch Monte Carlo in the verifier lays down a Poisson count of blockers uniformly in each of 120,000 disks, locates the nearest point to the center, and tests the force criterion at every digitized stress. Its maximum absolute error against the accessible fraction above is 0.00336. This checks the mechanics-to-statistics calculation, not the assumed microstructure. Even a hypothetical 300 minutes at 30 MPa would consume about 8,932 sites per square millimeter from the fitted rate. In the experiment the stress instead relaxes. The prefactor incorporates both availability of favorable sites and their kinetic mobility.

## What the experiment can distinguish

Only $\lambda\tau^2/K^2$ is fixed by the stress scale. The same functional form can result from thermal nucleation with a reduced effective barrier, and unknown stress-dependent prefactors give further degeneracies. A fit to Fig. 5 cannot uniquely identify the process. The geometric mechanism explains the small scale and preserves the measured dependence with a falsifiable requirement on release strength and free span. It predicts $s_g\propto\lambda^{1/4}$ at fixed tension and compliance, and a cutoff below $\sqrt{4\tau/(KR)}$ for fixed maximum radius. Mapping the span survival function and release inclinations on buried boundaries provides an independent test. Stronger anchoring or inadequate free spans would refute this realization. At fixed microstructure the temperature dependence enters chiefly through mobility and material parameters, without the explicit thermal $T^{-1/4}$ factor.
