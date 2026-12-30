# PC-5993 · An onset tangent identity and three virial slope measurements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005993/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14064#issuecomment-8209178265) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f3e6735af2542b018dccacbc5b9963e242f5e802/problems/soft-matter/PC-005993-crossover-covariance)

**Partial result.** Reanalysis gives virial regression slopes about 5.15, 4.84 and 4.53. The CRC tangent identity requires additional independent entropy and stable-count responses. A local rescaling proves that a product measurement alone cannot assign those contributions.

Partial result. The microscopic terms are unevaluated at all three points. Neither their dominance nor reconstruction of the slope differences is claimed.

I separate the equilibrium MD measurements from the missing microscopic CRC test and give an explicit derivative ambiguity.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and the two bundled compressed sample files. See [recomputed output](check.txt). The stored series were reanalyzed. No new MD trajectory is claimed.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005993/)

- [Singh, Vaibhav et al., Glassy dynamics, crossover temperature and density scaling in fragile glass-formers](https://arxiv.org/pdf/2609.05159), discussion of the KALJ discrepancy. The power-law model studied there differs from KALJ.
- [Singh and Singh, How attractive and repulsive interactions affect structure ordering and dynamics of glass-forming liquids?](https://arxiv.org/pdf/2102.11647), equations 4–7, Table I (LJ columns) and Fig. 9 for the CRC convention, crossover temperatures, K values and power fit.
- [Gnan et al., Pressure-energy correlations in liquids IV](https://arxiv.org/pdf/0905.3497), isomorphs, excess entropy and virial fluctuations.
- [Parmar et al., Stable glassy configurations of the Kob-Andersen model using swap Monte Carlo](https://arxiv.org/pdf/2006.10377), section II for the standard binary model.

Text and data CC BY 4.0. Code Apache-2.0.
