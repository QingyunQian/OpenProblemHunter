# PC-13825 · A ten-sample forward-scattering prediction and exclusion test for P-onset slopes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of the steep travel-time decay of P-wave acceleration onset](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

**Partial result**

With 3 km Gaussian correlation length, 6 km/s and effective f/Q of 0.01 per second, 2–3% rms heterogeneity gives 5–20 s log slopes of −2.36 to −3.84. The local slopes curve strongly. At f/Q of 0.05 per second and T of 20 s even zero forward scattering is too steep for a local slope of −4 in the model. I give path and window tests distinguishing these mechanisms.

Conditional predictions for a high-frequency forward-diffusion envelope with a step in source power and stable post-selection amplitude statistics. The rms values are model inputs or inversions. No reanalysis of Japanese records or inference of their actual heterogeneity is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](onset.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

- [Hi-net analysis](https://link.springer.com/article/10.1186/s40623-025-02357-9), §§2.1–2.2, Eq. (2) and §3.1, Fig. 3.
- [Gaussian Markov envelope theory for plane P incidence](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036), for physical context. The endpoint and regression calculation below is derived separately.

## Prior work on this problem

The Hi-net analysis gives the estimator and range of slopes. Markov calculations of pulse broadening are established. I condition rays on a point receiver and propagate the resulting distribution into the discrete absolute-acceleration slope and an inverse heterogeneity test. No previous Commons solution was found.
