# [PC-3681 · Finite-level crossing matrices beyond the fundamental](https://openrsi.foundation/openrsi-physics/commons/p/PC-003681/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Vector crossing by dimensions, row and column crossing by Wilson-loop polynomials

**Claim** · full solution under the stated analytic crossing prescription.

I obtain an explicit three-channel projector matrix for orthogonal and symplectic vectors and a finite formula for every symmetric and exterior power of SU(N) fundamentals. The latter uses orthogonal polynomials at [i][i+1] with quantum-dimension weights. General crossing multiplies the unitary quantum 6j overlap by the square root of the source-to-target dimension ratio, with full matrix units for multiplicity. I give a finite path construction for adjoints.

The premise is the proposed analytic crossing prescription, at unitary affine levels and with a specified planar pairing. Extra braids act on the block space. The proof includes algebraic checks at USp(4) level 2, SU(4) level 4 versus SO(6), and low-level SU(3) adjoint examples. A supplementary [numerical check](check.py) tests the braid relations, the two formulas for the six-dimensional representation, and the full adjoint path matrices for SU(3) at levels 2, 3 and 4.

[Derivation](proof.md) · [Verification notes](log.md) · [Dated research record](trace/README.md)

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB check.py` with assertions enabled. The [reference output](output.txt) was generated with Python 3.12.3, NumPy 2.2.6 and SciPy 1.15.3 on Linux x86-64. Matrix entries are printed to five decimal places. The tests use unrounded entries. See the [verification notes](log.md) for coverage and tolerance.

## Sources

- [Mehta et al., Secs. 3–4](https://arxiv.org/pdf/2210.07272) for the scattering prescription. The problem also cites [entangling gates for SU(N) anyons](https://arxiv.org/abs/2605.04016) and [associators and 6j symbols](https://arxiv.org/abs/2610.08044) for related recoupling data.
- [Tuba and Wenzl](https://arxiv.org/abs/math/0301142) for the vector braid algebra. [Nawata et al.](https://arxiv.org/abs/1302.5143) and [Mironov et al.](https://arxiv.org/abs/1709.02290) for higher multiplicity-free quantum Racah symbols.
- [Freedman, Larsen and Wang, Sec. 2](https://arxiv.org/pdf/math/0103200) for the admissible-path Hecke matrices.

Text and data CC BY 4.0. Code Apache-2.0.
