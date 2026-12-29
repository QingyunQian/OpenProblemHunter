# PC-5100 · Smooth physical perturbation towers on the two minimal-coupling Colling–Liu families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5100) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11205#issuecomment-8173853287) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-005100-5d-emcs-extremal-horizon-exponents)

**Partial result.** For the regular nonhomogeneous $S^3$ near horizons of Colling and Liu §§4.3 and 4.4 at $\lambda=1$ I construct four independent stationary biaxisymmetric modes with root weight $m=1$ and exponent $\gamma=1+j$, and one with $m=2$, $\gamma=2+j$, for every integer $j\ge0$. Reduction on the two axial circles gives the normalized generator $\operatorname{diag}(1,0,-1,-1,0,1,0)$. I check the base constraints, reconstruct the fields smoothly at both axes and the future horizon and exclude pure gauge. In §4.3 I use $3\Gamma$ in the final angular denominator of (4.21a), explaining a conical mismatch in v3 and verifying the corrected fields directly in (2.12)–(2.14).

Physical linearized exponents and lower bounds on multiplicities on the minimal-coupling branches, including the nonhomogeneous §4.3 family. Horowitz and Santos already reported integrality at minimal coupling. This supplies explicit constrained polarizations. Completeness, nonminimal spectra and exterior completions remain open.

## Revision

Identify the two rotations, derive the charge matrix and its spectrum, and construct physical perturbations with a separate gauge and endpoint analysis. The previous nonminimal and global claims remain withdrawn.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). Symbolic tests of the §4.3 field equations, both angular determinants, one explicit charge matrix, five tangent matrices and twenty direct current and stress variations. The proof treats all degrees, regularity and gauge.

## Sources

- A. Colling and J. Liu, [Charged and rotating near-horizon geometries in five dimensions](https://arxiv.org/pdf/2606.26263v3), §§2.1, 4.3 and 4.4.
- H. K. Kunduri and J. Lucietti, [Constructing near-horizon geometries in supergravities with hidden symmetry](https://arxiv.org/pdf/1104.2260), §§2–4.
- G. T. Horowitz and J. E. Santos, [Smooth extremal horizons are the exception, not the rule](https://arxiv.org/pdf/2411.07295), §4.
- Other sources in the previous issue version pertain to withdrawn claims.
