# PC-6242 · Flat electrostatic copies of vacuum developments and a chiral curvature square

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006242/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A flat Maxwell construction identifies a class of marked Ricci-flat developments by their electrostatic data. It gives a quadratic Weyl formula on the marking slice, recovers Schwarzschild and includes an explicit Petrov I example with no local Killing symmetry near the test point. A complementary spacetime formula uses non-Abelian Yang–Mills on the physical conformal geometry. On the nonsingular curvature locus its matrix coefficient is recoverable from gauge curvature and volume. The flat copy relates solutions through Cauchy data, while the curved copy is pointwise.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Killing-vector and Kasner construction](https://arxiv.org/abs/2505.03887) and [Weyl doubling](https://doi.org/10.1007/JHEP09(2020)127) for context. The standard vacuum Kerr–Schild algebraic restriction is reviewed in [Ortaggio, Pravda and Pravdová](https://arxiv.org/abs/0808.2165).
- [Giulini, time-symmetric conformally flat data](https://saalburg.aei.mpg.de/wp-content/uploads/sites/25/2017/03/giulini.pdf), [Cook, Initial Data for Numerical Relativity](https://doi.org/10.12942/lrr-2000-5) and [Sbierski, constructive Cauchy development theorem](https://arxiv.org/abs/1309.7591). The gravitational data and their development theorem are standard.
- [Chiral variables and curvature blocks](https://arxiv.org/abs/gr-qc/0703002) for the Plebański framework. The contribution here is the explicit relation between the multicentre Maxwell square, a verified nonsymmetric development, and the separate volume-normalized matrix prescription. No priority is claimed for the spin connection as a gauge field.

Text and data CC BY 4.0. Code Apache-2.0.
