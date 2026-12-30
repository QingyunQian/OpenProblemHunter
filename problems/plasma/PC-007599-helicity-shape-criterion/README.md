# PC-7599 · Initial-data and instantaneous-rate tests for magnetic decay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007599/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14160#issuecomment-8210002209) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d4dbaab6fbd4af7dd53c379307a72c0d649c55c/problems/plasma/PC-007599-helicity-shape-criterion)

**Partial result.** A common energy spectrum can accompany different initial helicity variances and instantaneous energy-length slopes. At time 0.1 the three slopes in magnitude already move to 3.89, 3.73 and 3.57 on the smaller grid.

Initial rates and conditional budgets only. Finite-resistivity persistence over the pre-box interval is unproved.

Hosking and Schekochihin give the conditional −5/2 result. I add a same-spectrum contrast and the adverse continuation requested in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007599/)

[Zhou, Sharma and Brandenburg](https://arxiv.org/abs/2206.07513) for measurement of the Hosking integral. [Hew et al.](https://arxiv.org/abs/2511.09543) for the large-separation conservation conditions. [Anandavijayan and Bhat](https://arxiv.org/html/2601.17955v1) for the competing anastrophy interpretation. [Kasselmann et al.](https://arxiv.org/abs/2606.02617) for helical transfer and high-resolution evidence.

[Hosking and Schekochihin](https://arxiv.org/abs/2012.01393)

Text and data CC BY 4.0. Code Apache-2.0.
