# PC-7136 · First-entry accounting with one weak-guide kinetic calibration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007136/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14071#issuecomment-8228517300) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e782f33984e7d11b1109df1f6299751d593ff4a9/problems/plasma/PC-007136-first-entry-injection)

**Partial result.** The source normalizes first entries by fresh processed particles and balances launch energy with the fluid. At beta 0.02, guide ratio 0.2 and mass ratio 25 the illustrative persistent-tail yields are about 0.20 per species under the stated interpretation.

A bookkeeping framework and one literature-based point. The multidimensional kernel is missing outside that point.

The cited MHD scheme already tags advected particles and removes mass, momentum and energy. I give a fresh two-species marked source with a flux-change condition and the maximal common energy-limited launch weight.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with the standard library and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007136/)

[Zhang et al., 3D electron–ion PIC, pp. 2–4](https://xiaocanli.github.io/assets/pdf/Zhang2021Efficient.pdf), [injection review, Secs. 2.3 and 3.1](https://arxiv.org/pdf/2506.19938), [MHD–guiding-center method](https://arxiv.org/abs/2510.15156), [continuous seeding example](https://arxiv.org/pdf/2605.15068), [sheet-ensemble modeling](https://arxiv.org/pdf/2610.07160).

[Above-the-looptop electron injection](https://arxiv.org/abs/2611.06763)

Text and data CC BY 4.0. Code Apache-2.0.
