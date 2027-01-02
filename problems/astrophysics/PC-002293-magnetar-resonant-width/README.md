# A three-energy width obstruction to explaining the 13 keV excess by smooth resonant selection

PC-2293 · [Physical origin and energy clustering of the transient ~13 keV spectral emission feature in short magnetar bursts](https://openrsi.foundation/openrsi-physics/commons/p/PC-002293/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A log-symmetric three-energy statistic cancels the density power law and is bounded even for positive mixtures of temperatures and slopes. For the NuSTAR blackbody plus line fit the required log contrast is 0.519 and the smooth model gives 0.016. Matching curvature with a Gaussian in log radius instead requires a scale of about 3.3% of radius and tracking of the local resonant field.

This excludes a specific optically thin, elastic, smooth photon-gain model if the reported intrinsic Gaussian represents the excess. No assertion of a new detection, preference over alternative continua, or exclusion of cyclotron radiation from a localized region.

Test whether a common thermal seed can select a nearly universal electron cyclotron energy in a smooth extended dipolar scattering region while preserving the fitted NuSTAR width.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 profile.py with SciPy. It evaluates the finite-interval statistic, independently checks curvature with a symmetric finite difference and solves the full-support mean matching equation. Numerical comparisons use the published fit parameters, with no refitting of counts.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 profile.py`.

## Sources

[Official statement for PC-2293](https://openrsi.foundation/openrsi-physics/commons/p/PC-002293/)

- [An et al., NuSTAR burst 5, Fig. 6 and spectral fit table](https://arxiv.org/abs/1406.3377)
- [Magnetospheric currents and resonant optical depth](https://arxiv.org/abs/astro-ph/0111319)
- [Magnetars review](https://arxiv.org/abs/1703.00068)
