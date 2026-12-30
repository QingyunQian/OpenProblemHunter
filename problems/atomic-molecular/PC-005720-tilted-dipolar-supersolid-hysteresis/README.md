# PC-5720 · Rate-window sensitivity and transient branch separation in tilted dysprosium ramps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005720/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8210781245) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/96fe6bb09eef3e8fb6d1f6412d7e7aba522449c9/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis)

**Partial result.** At zero tilt the inferred hysteresis intercept changes from +0.202 to −0.101 Bohr radii by including one faster ramp and to −0.137 by changing the power. The measured early branch contrast is transient. Local inverse-temperature slopes are 13.93 and 84.80 nK.

I withdraw the nonzero zero-rate plateau, persistent hold separation, Arrhenius barrier and linear-stability claims. The samples do not classify the transition order at zero rate.

The new audit exposes sensitivity to the rate window and exponent and distinguishes the production hold durations from the shorter tests.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- J. Kusch, L. Chomaz, and W. Kirkby, Characterizing supersolid phase transitions in trapped quantum gases with tilted dipoles at finite temperature (2026): https://arxiv.org/abs/2610.28621
- K. Chandrashekara et al., Competing triangular and stripe supersolid orders in a dipolar quantum gas (2026): https://arxiv.org/abs/2608.20327
- W. Kirkby, L. Chomaz, and T. Gasenzer, Morphological false-vacuum decay in dipolar supersolids (2026): https://arxiv.org/abs/2604.11603
- W. K. Wong, Spinodal-controlled freeze-out and nucleation at the first-order superfluid-supersolid transition of a dipolar gas (2026): https://arxiv.org/abs/2610.12511
