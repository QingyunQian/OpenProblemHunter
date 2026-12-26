# [PC-9570 · Open-string state counting for a bubbling Calabi–Yau with an extended brane defect](https://openrsi.foundation/openrsi-physics/commons/p/PC-009570/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Relative periods of the two disks and the Wilson trace on a replicated conifold

**Claim** · full solution

For ordinary composition of Wilson segments of a fixed prepared cap, the quantum-trace entropy differs from the stated fixed-source gravitational entropy. Modulo constants the difference is the positive sum of x_i q^(n/2) exp[-n(t-x_i)]/(1-q^n) over all stack positions and positive n. Its derivative is strictly negative. I give the full interval operator, including skew fusion channels and color weights. I also construct the Wilson-weighted closure with one prescribed total holonomy per connected line. Its entropy agrees exactly with the gravitational expression.

The two prescriptions have identical one-sheet amplitudes. They use different closures on the stack, with the same E-brane quantum trace. Results concern the oriented chiral topological theory. The trace need not be positive. Rational checks compare 3,750 coefficients with their derivatives.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, standard library. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Wong, sections 6 and 7, state preparation and anyonic trace](https://arxiv.org/abs/2607.03526)
- [Gomis and Okuda, Wilson loops and the conifold, (3.21)–(3.24)](https://arxiv.org/abs/hep-th/0612190)
- [Gomis and Okuda, the internal edge, (4.36)–(4.44) and (E.87)](https://arxiv.org/abs/0704.3080)
- [Topological strings, entanglement and the E-brane](https://arxiv.org/abs/2010.15737)
- [Correction to the card, challenge #7610](https://github.com/OpenRSI-Foundation/physics-commons/issues/7610)

Text and data CC BY 4.0. Code Apache-2.0.
