# Research log for PC-6634

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Separate the preparation of a cold state from the operation that entangles it. Two rotated positive-stiffness pulses suffice as alternative settings, with a noise budget that can be tested independently of the cooling data. A sum of two measured variances tests the actual output.

## Verification

The two pulse phases are 3π/2 and π/2. Reversing the orientation swaps the diagonal axes, so the smaller input witness is bounded using the full covariance trace alone. The two diffusion integrals give T/6 and T/2. I checked the frequencies, occupations and rates against the 35 V column of the supplement to 2409.04863. Post-selection and changed recoil both matter.

## Scope

This is a conditional design guarantee for the pulse and a specification of the needed measurements. The source did not implement the pulse. Its additional data involved post-selection and the reported decoherence in the cooling trap cannot be assigned to the pulse without measuring it.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006634/)

[1] [High purity two-dimensional levitated mechanical oscillator](https://arxiv.org/pdf/2409.04863), discussion after Fig. 3, supplementary Eqs. (1)–(6), section on the additional data set and Tables I–II.

[2] [Levitated optomechanics review](https://arxiv.org/pdf/2507.20905), for cooling and recoil context.

## Prior work on this problem

The high-purity two-mode experiment reported correlations short of entanglement. No earlier solution submission for this card was located.
