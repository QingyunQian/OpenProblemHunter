# PC-13825 · A ten-sample forward-scattering prediction and exclusion test for P-onset slopes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the steep travel-time decay of P-wave acceleration onset](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

**Partial result**

Using a 1–10% envelope pick at 3% rms, correlation length 3 km, speed 6 km/s and f/Q = 0.01 per second, the 5–20 s slope magnitude is 2.17–2.61. A 3% pick gives 2.43. The local slope changes strongly with the window and intrinsic attenuation.

Conditional predictions for a high-frequency forward-diffusion envelope with a step in source power and stable post-selection amplitude statistics. The rms values are model inputs or inversions. No reanalysis of Japanese records or inference of their actual heterogeneity is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](onset.py).

## Sources

- [Sato 1989](https://doi.org/10.1029/JB094iB12p17735) and [Sato 2007, spherical wave case](https://doi.org/10.1029/2006JB004437).

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

- [Hi-net analysis](https://link.springer.com/article/10.1186/s40623-025-02357-9), §§2.1–2.2, Eq. (2) and §3.1, Fig. 3.
- [Gaussian Markov envelope theory for plane P incidence](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036), for physical context. The endpoint and regression calculation below is derived separately.

## Prior work on this problem

Sato's Markov calculations establish the broadening mechanism. The added calculation propagates a moving pick into the Hi-net-style discrete regression, its inversions and matched window tests. No previous Commons solution was found.
