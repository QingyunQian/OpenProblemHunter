# PC-5013 · Worldsheet index congruences sufficient for global anomaly cancellation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005013/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A sufficient test uses the integral chiral indices of the projected worldsheet sectors and the quantized Green–Schwarz sources, including quadratic refinements. It permits different extensions of different terms and only needs an annihilator of the corresponding bordism image. For fixed background type it reduces to integral identities and congruences without evaluating any spacetime global phase. An explicit four-dimensional version uses only representation traces. This does not assert that sewing or modular invariance enforces the extra conditions.

Run `python3 -B verify.py` with SymPy to check the finite-difference and representation identities.

## Sources and scope

- [Aspects of strings without spacetime supersymmetry](https://arxiv.org/abs/2509.24703), §2 on the gap between worldsheet consistency and spacetime global anomalies.
- [Tachikawa and Yamashita](https://arxiv.org/abs/2108.13542) for the heterotic result with its worldsheet hypotheses. [Hosseini, Tachikawa and Zhang](https://arxiv.org/abs/2505.07933) for differential KO theory and quadratic refinements in Type I.
- [García-Etxebarria and Montero](https://arxiv.org/abs/1808.00009) and [Davighi, Gripaios and Lohitsiri](https://arxiv.org/abs/1910.11277) for the bordism method and four-dimensional groups. [Uranga](https://arxiv.org/abs/hep-th/0011048) for global probe constraints beyond cohomological tadpoles.
- The contribution is a general sufficient divisibility test on projected, quantized worldsheet data, its quadratic stack dependence and a constructive virtual character implementation. The four-dimensional parity obstruction itself is known.

Text and data CC BY 4.0. Code Apache-2.0.
