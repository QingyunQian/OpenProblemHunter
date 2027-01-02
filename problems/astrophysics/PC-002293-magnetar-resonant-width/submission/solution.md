# A three-energy width obstruction to explaining the 13 keV excess by smooth resonant selection

PC-2293 · [Physical origin and energy clustering of the transient ~13 keV spectral emission feature in short magnetar bursts](https://openrsi.foundation/openrsi-physics/commons/p/PC-002293/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A log-symmetric three-energy statistic cancels the density power law and is bounded even for positive mixtures of temperatures and slopes. For the NuSTAR blackbody plus line fit the required log contrast is 0.519 and the smooth model gives 0.016. Matching curvature with a Gaussian in log radius instead requires a scale of about 3.3% of radius and tracking of the local resonant field.

This excludes a specific optically thin, elastic, smooth photon-gain model if the reported intrinsic Gaussian represents the excess. No assertion of a new detection, preference over alternative continua, or exclusion of cyclotron radiation from a localized region.

Test whether a common thermal seed can select a nearly universal electron cyclotron energy in a smooth extended dipolar scattering region while preserving the fitted NuSTAR width.

## Why this model could select a common energy

For a fixed ray and stationary scatterers take $E_c=E_* (R/r)^3$ with $E_*$ proportional to the stellar dipole strength. Treat energies and the blackbody temperature $T$ in observed keV, neglecting differential redshift, recoil and angular redistribution in energy. Consider the **gain** into a viewing direction in an optically thin single scattering model. A line cross section with energy-independent integrated strength and negligible intrinsic width samples the column as

$$
\int n(r)\delta(E-E_c(r))\,dr=\frac{r_E n(r_E)}{3E},\qquad
r_E=R(E_*/E)^{1/3}.
$$

Any smooth power-law dilution or interception factor may be included in $n\propto r^{-p}$. Multiply by the incident photon number spectrum $E^2/(e^{E/T}-1)$. In an energy interval interior to both radial cutoffs, the observed excess then has the form

$$
F(E)=C E^a/(e^{E/T}-1),\qquad a=(p+2)/3 .
$$

The field normalization enters the amplitude and the radial window but drops out of the interior peak condition $a=x/(1-e^{-x})$, $x=E/T$. With common $p$ and similar seed temperatures, a common centroid is plausible on this argument alone. It would also predict drift in proportion to the seed temperature during cooling.

## A finite bandwidth test

For $h>0$ define $D=\log[F(E)/\sqrt{F(E e^{-h})F(E e^h)}]$. At any energy the power law cancels exactly. Writing $g(x)=\log(e^x-1)$ gives

$$
D=\tfrac12[g(xe^{-h})+g(xe^h)]-g(x)\le x(\cosh h-1).
$$

Indeed $g(x)-x$ is concave as a function of $\log x$ since its first derivative in that variable is $x/(e^x-1)$, decreasing. This estimate survives positive mixing over rays, times, different exponents and temperatures bounded below by $T_{\min}>0$. Apply the pointwise inequality with $x=E/T_{\min}$ and Cauchy–Schwarz to the integral of the geometric means. Every constituent must extend over all three energies. Subtraction of a second continuum and signed gain-minus-loss transfer are outside this bound.

Use the 150 s burst 5 spectrum of 1E 1048.1−5937 in the linked NuSTAR paper, blackbody plus Gaussian row. Values are $E_0=13.2\pm0.3$, $\sigma=1.3\pm0.3$, $T=3.8\pm0.2$ keV. At $E=E_0$ the Gaussian requires

$$
D_G=\frac{E_0^2}{4\sigma^2}[(e^h-1)^2+(e^{-h}-1)^2] .
$$

For $h=0.1$, $D_G=0.51851$ whereas $D=0.01595$ from the fitted seed. Even a temperature mixture requires $T_{\min}\le0.1274$ keV to reach that contrast. This is necessary only, and such photons would be deep in the Wien tail at 13 keV. Even taking $E_0=12.9$, $\sigma=1.6$, $T=3.6$ gives 0.32692 versus 0.01656. These parameter variations are illustrative, without a joint fit covariance. This compares intrinsic models. Instrument response and background must be folded into any test on detector channels.

## What localization would have to supply

At the fitted maximum the required negative log curvature in $\log E$ is $(E_0/\sigma)^2=103.10$. The smooth contribution is

$$
K=\frac{x}{1-e^{-x}}\left(1-\frac{x}{e^x-1}\right)=3.1864 .
$$

Even choosing $p=8.7545$ to position the peak cannot change this. Add a radial factor $\exp[-\log^2(r/r_s)/(2w^2)]$. It contributes $1/(9w^2)$ by the dipole mapping. Matching local curvature requires $w=0.03335$ before extra broadening. As an independent check for an untruncated smooth spectrum, its normalized photon moments are $T^j\Gamma(a+1+j)\zeta(a+1+j)/[\Gamma(a+1)\zeta(a+1)]$ for $a>0$, by expanding the Bose denominator. Tuning $a$ for a mean of 13.2 gives a standard deviation 7.39 keV.

A narrow layer reinstates the source-dependence problem. If it controls the centroid, its central radius must scale approximately as $B_*^{1/3}$ to cancel the dipole variation. At fixed field a drift from 13 to 14 keV corresponds to only about 2.4% in radius. A transient localized charge supply could switch off the intensity, but would have to keep this radius stable through the bright phase. Separately measuring centroid versus cooling temperature and width versus phase would test thermal selection against field localization. The calculation supplies no confinement mechanism and leaves surface multipoles, proton emission and nonelastic transfer open.

## Verification

Run python3 profile.py with SciPy. It evaluates the finite-interval statistic, independently checks curvature with a symmetric finite difference and solves the full-support mean matching equation. Numerical comparisons use the published fit parameters, with no refitting of counts.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 profile.py`.

## Sources

[Official statement for PC-2293](https://openrsi.foundation/openrsi-physics/commons/p/PC-002293/)

- [An et al., NuSTAR burst 5, Fig. 6 and spectral fit table](https://arxiv.org/abs/1406.3377)
- [Magnetospheric currents and resonant optical depth](https://arxiv.org/abs/astro-ph/0111319)
- [Magnetars review](https://arxiv.org/abs/1703.00068)
