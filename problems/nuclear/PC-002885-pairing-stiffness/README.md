# PC-2885 · A solvable shell gap, a free depletion exponent and a cross-system stiffness test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13642#issuecomment-8205494785) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a33ba1b6fa2e839485dd575b036d926979e9364b/problems/nuclear/PC-002885-pairing-stiffness)

**Partial result.** A transferable dimensionless shell model fitted to the two isospin locations predicts peak heights 0.367 and 0.381 and two-colour peak positions 1.52 and 1.56 in onset units. An independent two-colour fit shows that a peak at 2 does not determine its pressure. No representation-based quantitative transfer is established.

Partial thermodynamic and model diagnostic. There is no controlled microscopic expansion at either observed peak. No inference about a physical three-colour baryonic peak follows.

The review identified the fixed-exponent ambiguity. I free the exponent, change the pressure denominator to the integral from onset and include an explicit shell gap equation and a cross-system prediction. I withdraw the two-colour pressure exclusion.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002885/)

[Source review](https://arxiv.org/pdf/2607.04624) · [Iida and Itou](https://arxiv.org/pdf/2207.01253) · [Brandt, Cuteri and Endrődi](https://arxiv.org/pdf/2212.14016) · [Kawaguchi and Suenaga](https://arxiv.org/pdf/2402.00430) · [Fukushima and Minato](https://arxiv.org/pdf/2411.03781)

Text and data CC BY 4.0. Code Apache-2.0.
