# PC-1266 · When dark bare ice gives a reachable tropical waterbelt

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001266/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A conserving three-thermal-layer aquaplanet separates a low-latitude branch from one reached on cooling. A 16-case comparison quantifies how the bare-ice contrast combines with convergence and two cloud effects. The intervals are model results, conditional on the specified dry belt and transport.

Run `python3 -B verify.py` using Python 3.12, NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Hörner and Voigt (2024)](https://esd.copernicus.org/articles/15/215/2024/esd-15-215-2024.pdf) compare zero-layer and three-layer ice and snow cover. [Hörner and Voigt (2025)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2025JD043568) analyze bare-ice extent, cloud masking and shortwave feedback. [Moinat et al.](https://arxiv.org/abs/2611.28357) illustrate waterbelt states in a different coupled climate setup. The 1,285 W m⁻² solar constant, 360-day year and approximately 50 m slab scale follow the first study. The prescribed closure parameters and the four-factor comparison are this experiment's choices.

Text and data CC BY 4.0. Code Apache-2.0.
