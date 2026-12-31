# PC-7282 · A sufficient fusion-rule class for exact Clifford operations without planar universality

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which planar anyon theories realize the full Clifford group with no universal gate set?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

**Partial result**

Partial result. In a multiplicity-free unitary braided fusion theory whose adjoint subcategory is pointed with elementary abelian 2-group of simples, every allowed planar channel on fixed registers has its Choi matrix in a finitely generated stabilizer cone. This excludes dense logical unitaries on any fixed encoding even with adaptive charge measurements. If a simple object of quantum dimension $\sqrt2$ exists, the theory also realizes the full qubit Clifford operations exactly.

The hypotheses are sufficient. No converse or general classification is claimed. C and U denote the two operational properties only. The result assumes fixed encodings as accuracy improves and charges leakage as error.

## Reproduction

Run `python3 verify.py` in submission/. It checks the binary endpoint algebra, two-block commutation and the corrected teleportation branches for Hadamard, phase and controlled-NOT. The fusion-category proof is analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

[1] Bravyi and Kitaev, [Universal quantum computation with ideal Clifford gates and noisy ancillas](https://arxiv.org/abs/quant-ph/0403025), p. 1. For braid density versus adaptive universality see also [TQC 2025, article 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf).

[2] [Implementing arbitrary phase gates with Ising anyons](https://arxiv.org/abs/0911.2691) for the familiar Ising setting. For generalized Tambara–Yamagami fusion rules see [Liptrap](https://arxiv.org/abs/1002.3166).
