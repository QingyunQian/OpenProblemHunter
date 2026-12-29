# PC-7078 · Joint thermal and inflow stability of magnetized, opaque AGN disks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007078/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A local stability map gives separate thresholds for temperature and surface-density responses, including a stress delay. The same observed depth–pressure relation can correspond to damped or growing rings. An exact saturation test and a transfer function explain what can still vary in a stable disk. Predictions are conditional on the measured transport derivatives and the stated scale separation.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[AGN disk review](https://arxiv.org/abs/2101.08839), [pressure-dependent stress](https://arxiv.org/abs/2606.31998), [global pressure support](https://arxiv.org/abs/2505.09671), [fixed magnetic pressure, section 2](https://arxiv.org/pdf/1601.06785), [OPALR20, sections 4.2 and 5.1](https://arxiv.org/pdf/1601.06836), [global convective variability](https://arxiv.org/abs/2006.08657).

Text and data CC BY 4.0. Code Apache-2.0.
