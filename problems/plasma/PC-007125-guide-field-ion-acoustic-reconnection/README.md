# PC-7125 · A scale constraint on sub-ion heating estimates in guide-field reconnection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007125/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14387#issuecomment-8230740419) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/plasma/PC-007125-guide-field-ion-acoustic-reconnection)

**Partial result.** For temperature ratio 20 and mass ratio 1836, a scale of three electron inertial lengths is sub-ion-gyroradius only above electron beta 360/1836 with the stated convention. This excludes the two low-beta numerical applications. The guide-field heating inference is withdrawn.

A consistency condition on length scales only. No instability, anisotropy reversal or heating efficiency has been established.

I withdraw the Suite 6C guide-field comparison because ion gyromotion is missing and the perpendicular moment was misidentified. I retain the necessary scale condition only.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B audit.py with the standard library. See [audit.txt](audit.txt). The historical verify_all.py is used only to inspect the ion pusher. Its particle simulations cannot support the withdrawn conclusions.

## Sources

- https://arxiv.org/abs/2505.08983
- https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F7B49872B868515590E66A9DE494DB62/S002237782510113Xa.pdf/role_of_ion_acoustic_instability_in_magnetic_reconnection.pdf
- https://arxiv.org/abs/2407.06020
- https://arxiv.org/abs/2309.05563
- https://arxiv.org/abs/1204.5809
