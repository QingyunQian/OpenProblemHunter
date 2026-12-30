# PC-6904 · Threshold slices and field-dependent alphabets for the K3 banana

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006904/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14072#issuecomment-8209184363) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2efd5e2ab7a7b1f824f7563fceed48143d6c7f59/problems/high-energy/PC-006904-relative-kernels)

**Partial result.** Allowing every moving threshold slice obstructs a universal finite alphabet. For the banana graph the three-class statement assumes the full period field. A smaller coefficient field admits a two-letter iterated representation.

Only the unrestricted slice comparison and the specified relative systems are treated. No criterion from periods, moduli and singular fibres alone is established.

The review points out the known modular representation in Eq. (2) of arXiv:2207.12893. I derive the ordered double integration that reconciles it with the full-period-field count and separate independent invariants from moving slices.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with the standard library. [Results](check.txt) include the symmetric-square identities, residue tests and an exact polynomial check of the ordered integration.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-006904/)

[Snowmass](https://arxiv.org/pdf/2203.07088) · [SAGEX §4.4](https://arxiv.org/pdf/2203.13014) · [BKV period equation](https://arxiv.org/pdf/1406.2664) · [Multi-scale systems](https://arxiv.org/pdf/2504.17757) · [Canonical constructions](https://arxiv.org/pdf/2503.20655) · [Three equal masses](https://arxiv.org/abs/2511.19245) · [Four unequal masses](https://arxiv.org/abs/2507.23061)

[Three-loop banana integral, Eq. (2)](https://arxiv.org/pdf/2207.12893).

Text and data CC BY 4.0. Code Apache-2.0.
