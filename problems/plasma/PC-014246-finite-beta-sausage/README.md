# PC-14246 · Finite-beta and thermal tests of the 25-second flare sausage interpretation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014246/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A pressure-balanced hot step cylinder has an independent period obstruction at the quoted diameter. Five heating prescriptions give net damping when conduction and compressive viscosity are included. Enlarging the cylinder to recover the period yields a quantitative marginal-heating threshold, including a high-density sign change.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Tian et al.](https://arxiv.org/pdf/1605.01963) give the flare setting. [Flare pulsation review](https://arxiv.org/abs/1802.04180) and [the finite-field cylinder calculation](https://arxiv.org/pdf/2502.01485) give context.
* [Kolotkov et al.](https://arxiv.org/pdf/2010.03364) discuss heating powers and thermal stability. [Transport and thermal imbalance in hot loops](https://arxiv.org/pdf/2011.14519) provides coefficient conventions. The selected powers and normalizations are modeled sensitivities.

Text and data CC BY 4.0. Code Apache-2.0.
