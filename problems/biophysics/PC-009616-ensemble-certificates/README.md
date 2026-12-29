# PC-9616 · Joint coordinate and population certificates from ensemble averages

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009616/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A finite witness construction decides attainable structural events and populations without choosing the number of true states. It is algorithmically exact for semialgebraic models. In a synthetic nonbiological oligomer with a continuous torsion, combined distance and scattering averages identify two basins but leave their mirror weights arbitrary. Rational certificates cover every allowable torsion under noise.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Mattingly, Evans and Cossio](https://arxiv.org/abs/2606.14449) discuss data-dependent identifiability at chosen resolution. [Maximum-occurrence analysis](https://pubmed.ncbi.nlm.nih.gov/20822180/) precedes the population-bound aspect of this work.
* [Di Dio and Schmüdgen](https://arxiv.org/abs/1809.00584) discuss the measurable moment theorem and moment cones. Here the witness reduction includes variable coordinates, calibration and structural events, with a certified continuous example.

Text and data CC BY 4.0. Code Apache-2.0.
