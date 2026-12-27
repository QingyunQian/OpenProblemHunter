# PC-15182 · Finite-copy current insertions separate quadrature phase, bright normalization and count remainders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15182) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

The finite-N factorial moment splits into zero, one and two disturbed emitters. Two-time currents determine the bright leading term but generally cannot fix the whole answer. Independent soft-core and eight-site Hubbard integrations find projected sign reversals and a normalization-induced inversion of the harmonic ordering in both systems.

Derives and numerically tests the finite-copy decomposition across the two resonances, including the connected remainder at weak lines.

Partial result. These are independent integer-harmonic calculations, not a pointwise reproduction of the published peak-selected data. The atomic propagation box and boundary differ, and its nearly cancelling lines remain sensitive to refinement.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Lange et al., Eqs. (32)–(33) and Appendix A](https://arxiv.org/abs/2512.14174), [published version](https://doi.org/10.1103/3n7b-m3vt), [exciton study](https://doi.org/10.1103/wyk5-k8tk).
