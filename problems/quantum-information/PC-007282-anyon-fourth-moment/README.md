# PC-7282 · A fourth-moment criterion for planar anyons and a stabilizer class from fusion rules

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which planar anyon theories realize the full Clifford group with no universal gate set?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

**Full solution**

I give a necessary and sufficient hierarchy over planar fusion data. Exact Clifford coverage is checked by Pauli frame identities. Nonuniversality is the failure on every scalable encoding of a target-independent fourth-moment test with a fixed numerical gap. Separately, multiplicity-free theories with elementary abelian 2-group pointed adjoint part cannot be universal, including with adaptive measurements. Within this class a simple of dimension √2 suffices for all the required Clifford operations.

The general characterization is an infinite hierarchy of finite algebraic tests. It does not yield a finite list or a terminating algorithm for arbitrary categories. The fusion-rule subclass has a direct finite sufficient test. Universal approximation is on encoded inputs, with leakage charged as error. Precise scaling and protocol conventions are given in §1.

## Reproduction

Run `python3 verify.py` in submission/. It checks the binary endpoint algebra and measurement protocol on two encoded qubits and the constants in the fourth-moment criterion. The classification arguments are analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

[1] Bravyi and Kitaev, [Universal quantum computation with ideal Clifford gates and noisy ancillas](https://arxiv.org/abs/quant-ph/0403025), p. 1. For braid density versus adaptive universality see also [TQC 2025, article 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf).

[2] Bannai, Navarro, Rizo and Tiep, [Unitary t-groups](https://arxiv.org/abs/1810.02507), classification of finite unitary 4-groups. See also [Universality verification for a set of quantum gates](https://doi.org/10.1103/PhysRevA.105.052602) on tensor commutants for given unitary gates.

[3] Bouland and Giurgica-Tiron, [Efficient Universal Quantum Compilation](https://arxiv.org/abs/2112.02040), inverse-free Solovay–Kitaev theorem.

[4] [Implementing arbitrary phase gates with Ising anyons](https://arxiv.org/abs/0911.2691) for the familiar Ising setting. For generalized Tambara–Yamagami fusion rules see [Liptrap](https://arxiv.org/abs/1002.3166).
