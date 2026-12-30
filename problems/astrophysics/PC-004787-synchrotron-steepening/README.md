# PC-4787 · Selected-region steepening and restoration of the unresolved cooling break

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004787/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13699#issuecomment-8205987100) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b0e1ee533146db3742953823c37234b74f711973/problems/astrophysics/PC-004787-synchrotron-steepening)

**Partial result.** The post-entry kernel alone yields an electron increment 1+d. Counting equal pre-entry emission restores an increment of one, as does any fixed positive relative efficiency there in the high-energy limit.

Conditional spectral bounds and selection effects. No anomalous single break is established or fitted in an unresolved blazar.

The reviewer identified the missing pre-entry radiation. I include it explicitly and give the positive-efficiency crossover, while retaining the conditional slope test and the separate interpretation of the two Mrk 501 knees.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004787/)

[Jet review](https://arxiv.org/pdf/2012.13302), [Sol and Zech](https://arxiv.org/abs/2211.03580), [Abdo et al. on Mrk 501](https://inaoe.repositorioinstitucional.mx/jspui/bitstream/1009/1797/1/1%20Abdo_2011_ApJ_727_129.pdf#page=18), [Liodakis et al. on IXPE](https://arxiv.org/pdf/2209.06227).

Text and data CC BY 4.0. Code Apache-2.0.
