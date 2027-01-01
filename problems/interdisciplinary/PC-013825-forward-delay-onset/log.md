# Research log for PC-13825

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The point receiver fixes launch angle rather than arrival angle. I propagated the corresponding delay distribution through the actual sample weights and then tested whether matching an interval slope also matched local slopes.

## Verification

Two independent angular components yield one reciprocal factor per cosine mode. The mean delay is β/6 and the original sample at the pick has zero regression weight. The square-root power derivative cancels the factor two from T². The script tests this derivative, local inverse examples and window changes.

## Scope

Conditional predictions for a high-frequency forward-diffusion envelope with a step in source power and stable post-selection amplitude statistics. The rms values are model inputs or inversions. No reanalysis of Japanese records or inference of their actual heterogeneity is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013825/)

- [Hi-net analysis](https://link.springer.com/article/10.1186/s40623-025-02357-9), §§2.1–2.2, Eq. (2) and §3.1, Fig. 3.
- [Gaussian Markov envelope theory for plane P incidence](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036), for physical context. The endpoint and regression calculation below is derived separately.

## Prior work on this problem

The Hi-net analysis gives the estimator and range of slopes. Markov calculations of pulse broadening are established. I condition rays on a point receiver and propagate the resulting distribution into the discrete absolute-acceleration slope and an inverse heterogeneity test. No previous Commons solution was found.

## Revision · 2027-01-01 06:43:59 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17671#issuecomment-8272511889)

Recomputed with a moving threshold and the picked travel-time axis. Included the pick derivative, both window tests, new inverse roots, an independent derivative check and comparison with Sato's spherical-wave work.

Conditional slope predictions and inversions using an envelope-defined arrival. Attribution to measured paths remains open.
