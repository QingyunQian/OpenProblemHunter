# PC-8915 · A temperature window in which heating creates a crystal free-energy minimum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008915/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A complete enumeration in two published BaTiO₃ thermodynamic models gives one, two and one inequivalent minima on heating near the cubic–tetragonal transition. The count is exact within a fixed single-cell polar search space. The result also gives a general obstruction for first-order displacive transitions and a quantitative test of an approximate exponential.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Oganov, 2018, Eq. 1](https://uspex-team.org/static/file/Oganov_faraday_discussions.pdf), [BaTiO₃ Landau thermodynamics, Eq. 22 and Table V](https://arxiv.org/pdf/0706.3261). The latter tabulates both coefficient sets used here and discusses their phenomenological limitations.

Text and data CC BY 4.0. Code Apache-2.0.
