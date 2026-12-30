# PC-15887 · A conditional EOM subtraction and its sensitivity in radiative leptonic B decay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015887/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8210782358) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/816de6d2621eb8c0e907d025dff06e28f270b57c/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd)

**Partial result.** Conditional on the three rational bare inputs of the archived Suite 5, the finite difference is 3 − L_p. Correcting the Suite 8 implementation gives a model shift +2.9% for the 1.5 GeV cut and −1.0% for F_V at 1.5 GeV, with no claim that the input coefficients have been matched.

An algebraic consistency and sensitivity result. I withdraw the diagrammatic matching claims and all assertions of complete subleading-power coverage or improved theory uncertainty.

The review located the wrong constant in mech_D_E. The audit computes the exact rational difference before expansion and reruns all conditional tables with two photon-energy quadratures. No diagram calculation or Ward-identity verification is represented by these tests.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3, SymPy, NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2308.16436 (Cui, Shen, Wang, Wei, Eur. Phys. J. C 85, 1052 (2025))
- https://arxiv.org/abs/1804.04962 (Beneke, Braun, Ji, Wei, JHEP 07 (2018) 154)
- https://arxiv.org/abs/1803.06667 (Wang, Shen, JHEP 05 (2018) 184)
- https://arxiv.org/abs/1606.03080 (Wang, JHEP 09 (2016) 159)
- https://arxiv.org/abs/1703.02446 (Braun, Ji, Manashov, JHEP 05 (2017) 022)
- https://arxiv.org/abs/2106.13616 (Janowski, Pullin, Zwicky, JHEP 12 (2021) 008)
- https://arxiv.org/abs/1110.3228 (Beneke, Rohrwild, Eur. Phys. J. C 71, 1818 (2011))
- https://arxiv.org/abs/hep-ph/0402241 (Beneke, Kiyo, Yang, Nucl. Phys. B 692, 232 (2004))
- https://arxiv.org/abs/2611.18202 (Huang et al., 2026)
