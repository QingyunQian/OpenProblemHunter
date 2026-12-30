# PC-1266 · Waterbelt hysteresis conditional on a prescribed bare-ice belt

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001266/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14333#issuecomment-8228167499) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/interdisciplinary/PC-001266-waterbelt-attribution)

**Partial result.** In a conserving three-thermal-layer aquaplanet with a prescribed exposed belt, toggling the bare-ice contrast adds 8.616 W m⁻² to the cooling window and 0.794 W m⁻² to temperate–waterbelt hysteresis with the tropical convergence, cloud masking and shortwave feedback switches on. Without enhanced masking or convergence the dark-ice branch exists but is inaccessible on temperate cooling. A 16-case continuation separates the interaction effects and snow-cover sensitivity. The imposed cycles are far smaller than the variability scale of 1285 W m⁻² insolation. The melt test cannot show that the waterbelt branches remain unmelted under realistic forcing.

No snow budget predicts the exposure. The heat capacities affect no entry of the steady W/H table, and the ice layers enter that table only via their series conductance.

I add the amplitude threshold for failure of the no-melt bound. The continuation is a conditional annual comparison.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy. Compare the [output](check.txt).

For the extended comparison run python3 -B audit.py and compare [audit.txt](audit.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001266/)

[Hörner and Voigt (2024)](https://esd.copernicus.org/articles/15/215/2024/esd-15-215-2024.pdf) compare zero-layer and three-layer ice and snow cover. [Hörner and Voigt (2025)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025JD043568) analyze bare-ice extent, cloud masking and shortwave feedback. [Moinat et al.](https://arxiv.org/abs/2611.28357) illustrate waterbelt states in a different coupled climate setup. The 1,285 W m⁻² solar constant, 360-day year and approximately 50 m slab scale follow the first study. The prescribed closure parameters and the four-factor comparison are this experiment's choices.

Text and data CC BY 4.0. Code Apache-2.0.
