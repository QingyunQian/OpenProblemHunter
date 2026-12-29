# PC-4171 · Adjoint amplitude of the unmodified lightcone prescription and its normalization mismatch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4171) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11472#issuecomment-8164126577) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e7a163094482c23fd62d3d48669b5b8b556bd027/problems/PC-004171-lightcone-hamiltonian-adjoint-anyon)

**Partial result.** With the stated level dictionary, the unmodified lightcone calculation differs from the phase-adjusted result of arXiv:1404.6373 by $\lambda/\widetilde\lambda$. The coefficient mismatch begins at order $\lambda^3/N$. A compensating factor $Z_A=\widetilde\lambda/\lambda$ would be an imposed matching assumption.

The calculation covers the unmodified prescription. The microscopic origin of the discrepancy, including whether any selective vertex correction is justified, remains unresolved.

## Revision

Withdrew the physical matching argument and expressly separated the calculated result from an assumed finite renormalization.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B ratio.py
```

[Output](verification_output.txt). Checks the prefactor expansion, the leading absolute mismatch and the algebraic inverse. The integral derivation is analytic. Earlier matching diagnostics are superseded.

## Sources

- B. Gabai, J. Sandor, and X. Yin, "Anyon Scattering from Lightcone Hamiltonian: the Singlet Channel", JHEP 09 (2022) 145, https://arxiv.org/abs/2205.09144
- S. Jain, M. Mandlik, S. Minwalla, T. Takimi, S. R. Wadia, and S. Yokoyama, "Unitarity, Crossing Symmetry and Duality of the S-matrix in large N Chern-Simons theories with fundamental matter", JHEP 04 (2015) 129, https://arxiv.org/abs/1404.6373
