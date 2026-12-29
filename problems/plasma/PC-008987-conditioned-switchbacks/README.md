# PC-8987 · A conditional switchback slope with exact WKB variances

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008987/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Yes, nearly fourth-power conditional radial decay can coexist with third-power unconditional variances. A flux-balanced two-branch rotation predicts this without specifying the radial decay of the reversed population. An occupancy constraint and a moment test show what information beyond slopes would reject this explanation.

Run `python3 -B verify.py` using Python 3 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Tenerani et al., §§2–3, Table 1](https://arxiv.org/pdf/2109.06341) supply the observable and comparison slopes.
* [Ding et al., spherical polarization and the Gosling boost](https://arxiv.org/abs/2608.05091) provide related context for nearly constant-strength fluctuations. The present calculation treats the reversal mask and the running reference together.

Text and data CC BY 4.0. Code Apache-2.0.
