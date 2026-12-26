# [PC-3863 · Role of internal urban spatial morphology in modulating population-size scaling regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003863/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Population concentration predicts held-out city mass beyond population and spatial extent

**Claim** · full solution

Using 2,745 urban cores in 22 countries I derive a concentration penalty by aggregating local sublinear scaling and test it on 832 geographically held-out cities. At fixed population and occupied cell count, increasing the penalty by .05 predicts 12% lower built mass. It reduces held-out log MSE by 23.2% beyond extent and population. The fitted population exponent changes from .890 to .513 after both adjustments, mostly through extent. An extra slope interaction adds negligible predictive value. I test grid coarsening, population coverage, dropping China and reversing the holdout.

This is a 2015-population cross-section of the public visualization sample with composite built-stock estimates, country effects and within-country geographic transfer. Associations are predictive. No causal intervention or temporal growth exponent is inferred. The input CSV retains the source MIT notice.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Urban Scaling Laws](https://arxiv.org/abs/2404.02642), [Scaling of Street Network Centrality with City Population](https://arxiv.org/abs/2502.12006) and [One-Dimensional Urban Scaling](https://arxiv.org/abs/2501.12495) for previous theory and evidence.
- [Huang and Lu](https://doi.org/10.1038/s44284-026-00532-x), [preprint](https://arxiv.org/abs/2507.03960) and [their explorer at the exact source revision](https://github.com/kangning-huang/nested-scaling-city-mass/tree/b8aadf27f6259bceca1f5cbc412167db91879048) for the data, boundaries and neighborhood benchmark.

The [city sample](sample.csv) derives from Huang and Lu’s MIT-licensed explorer. Its [MIT notice](CITY_LICENSE.txt) applies. Other text and data CC BY 4.0. Code Apache-2.0.
