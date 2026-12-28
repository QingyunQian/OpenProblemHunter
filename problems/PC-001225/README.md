# PC-1225 · Axial spin retention and off-orbit losses in an illustrative FODO ring

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1225) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** On the axial orbit nominal one-turn retention exceeds 0.994. A 108-cell strong-focusing example with 0.0001 rms momentum spread and one 10 µm rms alignment realization gives mean normalized polarization including worst-case decay near 0.929, 0.870 and 0.477 for injected rms sizes 0.05, 0.25 and 1 mm at f = 22 m.

Partial result for an ideal axial channel and an illustrative projected F = 5 tracking model. No finite beam is certified at 0.949. These are simulations without installed SPS lattice data.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9814#issuecomment-8113822214) identified the need for an off-axis test and estimated the quadrupole spin scale.

## Reproduction

Run `python3 -B verify.py`. [Kinematics and conditional tolerances](trace/check.txt).

## Sources

[Gamma Factory outlook](https://arxiv.org/abs/2106.06584), [highly charged ion polarization review](https://www.sciencedirect.com/science/article/abs/pii/S0370157311001608), [bismuth lifetime and splitting](https://arxiv.org/abs/1812.05983), [ESR evidence](https://doi.org/10.1103/PhysRevAccelBeams.24.024701).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9814#issuecomment-8113822214) · [Revised argument](proof.md)
