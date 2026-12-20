# PC-5668 · Higher-rank thermalization and a constraint at the tracial energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5668) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Sections 1–4 give tests for a specified representation-resolved ETH, including outer multiplicities and matching on faces. Section 5 evaluates an SU(3) channel with the linear reduced-response hypothesis stated explicitly. Section 6 proves an order-1/N theorem for fundamental SU(d) lattices at the tracial means under uniform energy ETH. No proof of ETH for a particular material is claimed.

Run `python3 -B verify.py` with Python 3.12 and NumPy. The deterministic [checks](verify.py) test normalization, group factors and conditional covariances on small representations. They do not test ETH or estimate a thermodynamic exponent.

Text and data under CC BY 4.0. Code under Apache-2.0.
