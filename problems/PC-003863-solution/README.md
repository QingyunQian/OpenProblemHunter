# [PC-3863 · Role of internal urban spatial morphology in modulating population-size scaling regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003863/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Extent-sensitive gains from population concentration in held-out city mass predictions

**Partial result.** For 832 held-out cities in represented countries, adding concentration reduces log-MSE for built mass by 23.2% using every occupied resolution-7 cell. The gain drops to 2.3% with a 1000-resident extent threshold, or 7.6% when concentration is recomputed too. Resolution 6 gives 11.9% and about 6% lower mass in the stated contrast versus 12% at resolution 7.

One output and a position-blind unevenness statistic. No transfer to unseen countries or causal interpretation is established.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9238#issuecomment-8107019720) provides the 1000-resident controls. [Huang and Lu, Fig. 4](https://arxiv.org/abs/2507.03960) already derive the mechanism for local exponent 0.75. Here the city-level regression and held-out error comparison quantify the incremental association conditional on the chosen extent.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Urban Scaling Laws](https://arxiv.org/abs/2404.02642), [Scaling of Street Network Centrality with City Population](https://arxiv.org/abs/2502.12006) and [One-Dimensional Urban Scaling](https://arxiv.org/abs/2501.12495) for previous theory and evidence.
- [Huang and Lu](https://doi.org/10.1038/s44284-026-00532-x), [preprint](https://arxiv.org/abs/2507.03960) and [their explorer at the exact source revision](https://github.com/kangning-huang/nested-scaling-city-mass/tree/b8aadf27f6259bceca1f5cbc412167db91879048) for the data, boundaries and neighborhood benchmark.

The [city sample](sample.csv) derives from Huang and Lu’s MIT-licensed explorer. Its [MIT notice](CITY_LICENSE.txt) applies. Other text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9238#issuecomment-8107019720) · [Revised argument](proof.md)
