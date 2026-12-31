# PC-15887 · One-loop hard-collinear projection and the free two-particle EOM in B to photon decay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015887/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8233329214) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd)

**Partial result.** Four diagram numerators now generate both Taylor coefficients. In the free massless two-particle quotient, subtracting the leading kernel gives (1−2ε²)/[ε(1−ε)(1−2ε)], with finite part 3−L_p after the stated scale factor. This is a projected bare-kernel result. With the two questioned inputs both disabled, the conditional rate at the 1.5 GeV cut is 1.70928439 against 1.66658416 in units of 10⁻⁶ at 24 nodes.

The calculation fixes the restricted two-particle projection. An interacting operator subtraction and a physical one-loop shift of the form factors remain unproved. The numerical example tests dependence on assumed expressions.

The previous audit took the rational functions as inputs. The new script starts from the open chains in the original calculation, generates the longitudinal and transverse coefficients separately and compares two reductions of all 133 integral indices. The numerical audit switches the adjoint and magnetic inputs independently and restores each changed block in turn.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

From this directory run python3 -B verify_all.py with SymPy, NumPy and SciPy. Compare [the transcript](verification_output.txt). The analytic test uses no fitted coefficients or data. The independent numerical part varies assumed inputs. The projection code adapts the original calculation for this problem and adds the direct simplex check. The earlier session record predates these checks.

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
