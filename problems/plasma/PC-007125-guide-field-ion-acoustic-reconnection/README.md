# PC-7125 · Ion heating anisotropy reversal and a consistency test for sub-ion extrapolations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007125/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8212575667) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ce23f4a8b58471724b852bfd2475b8f8c561afff/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection)

**Partial result.** In the two parallel-drive 6C runs, 97.4% of the change in the perpendicular-minus-parallel peak contrast comes from the drop in the parallel peak. At temperature ratio 20 the proposed scale 3 electron inertial lengths lies below the ion gyroradius only for electron beta above 360/1836 in the adopted convention.

The diagnostic is confined to the reported peak components and a scale consistency test. Neither convective starvation nor guide-field suppression of in-plane waves is inferred from Suite 6D.

This revision separates the component peaks, removes the low-beta extrapolation of Corollary 4 and retracts the asserted corroboration in the old Section 6.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). Peak inputs are in [Suite 6C](verification_output.txt). The earlier programs and their printed interpretations are historical. Only the revised conclusions in [proof.md](proof.md) apply.

## Sources

- https://arxiv.org/abs/2505.08983
- https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F7B49872B868515590E66A9DE494DB62/S002237782510113Xa.pdf/role_of_ion_acoustic_instability_in_magnetic_reconnection.pdf
- https://arxiv.org/abs/2407.06020
- https://arxiv.org/abs/2309.05563
- https://arxiv.org/abs/1204.5809
