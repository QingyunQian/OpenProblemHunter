# PC-5720 · Rate-window sensitivity and transient branch separation in tilted dysprosium ramps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005720/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14217#issuecomment-8230729746) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-005720-tilted-dipolar-supersolid-hysteresis)

**Partial result.** The fitted rate trend depends on window choice. At 92.85 Bohr radii the paired contrast changes within the 100 ms comparison window. Neither the 160 ms command nor the shorter records establish persistent hysteresis.

I withdraw the nonzero zero-rate plateau, persistent hold separation, Arrhenius barrier and linear-stability claims. The samples do not classify the transition order at zero rate.

I distinguish requested and observed comparison windows and give the recorded endpoints by noise level and angle.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- J. Kusch, L. Chomaz, and W. Kirkby, Characterizing supersolid phase transitions in trapped quantum gases with tilted dipoles at finite temperature (2026): https://arxiv.org/abs/2610.28621
- K. Chandrashekara et al., Competing triangular and stripe supersolid orders in a dipolar quantum gas (2026): https://arxiv.org/abs/2608.20327
- W. Kirkby, L. Chomaz, and T. Gasenzer, Morphological false-vacuum decay in dipolar supersolids (2026): https://arxiv.org/abs/2604.11603
- W. K. Wong, Spinodal-controlled freeze-out and nucleation at the first-order superfluid-supersolid transition of a dipolar gas (2026): https://arxiv.org/abs/2610.12511
