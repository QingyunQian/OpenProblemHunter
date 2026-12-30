# PC-6821 · Conditional Bose interpolation and a finite-sample obstruction to torque certification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006821/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13726#issuecomment-8206187096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/optics-photonics/PC-006821-thermal-reversal)

**Partial result.** The six temperatures give an empirical zero near 173.2 K. A fifth-degree polynomial is slightly more accurate at the held-out points. A signed-spectrum null construction proves that no finite temperature table alone bounds the hot absolute spectral integral.

Interpolation on a previously solved device only. The required absolute spectral norm for the specific gear is unknown. No certified prediction from geometry is claimed.

The review proposed the polynomial comparison. I reproduce it, separate the conditional bound from the data and prove an obstruction to inferring its premise in the unrestricted signed-kernel class.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and Python standard library fractions and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-006821/)

[Reid et al.](https://arxiv.org/pdf/1708.01985), [self-propulsion](https://arxiv.org/abs/2405.15061), [self-torque](https://arxiv.org/abs/2412.03336) and [cylinders](https://arxiv.org/abs/2608.24967).

Text and data CC BY 4.0. Code Apache-2.0.
