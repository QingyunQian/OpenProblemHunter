# PC-5379 · A regular signed polynomial bolt on L(25,1) and finite-cutoff squashing tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5379) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12723#issuecomment-8185205280) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b3e744784c5619d21db20c8b01f29bc97d527229/problems/gravitation/PC-005379-5d-stu-separable-toric-solitons)

**Partial result.** For a polynomial Calabi-toric ansatz I give an exact half-line sign test. The signed p = −25 minimal solution extends smoothly across the null locus of its supersymmetric field, with integral gauge flux and a specified flat boundary connection. The strictly timelike parameter list misses this extension. Separately two p = 1 numerical shoots reach the same squashing observable at finite cutoff, with different gauge residuals.

I withdraw the complete classification. The sign test is within a polynomial ansatz. The explicit solution concerns the minimal truncation with particular boundary gauge data. No unrestricted product or orthotoric exclusion, new local ansatz, universal squashing range, or uniqueness verdict at fixed boundary data is claimed.

## Revision

The revised result separates exact global properties of one example from numerical shooting evidence. It withdraws the earlier completeness, unrestricted no-go and identical-boundary claims. The proof specifies the spin structure with its determinant line, the gauge patches and the flat holonomy at infinity.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The algebraic tests are symbolic. The numerical integrations report positive samples, cutoff effects and gauge residuals. They do not certify an infinite-radius boundary limit.

## Sources

[Lucietti and Ovchinnikov](https://arxiv.org/abs/2105.08542), Eqs. (1)–(3), (62), (65), (67), (133)–(136) and the restriction in Section 4.2. [Durgut and Kunduri](https://arxiv.org/abs/2307.02466) for the vector-multiplet soliton ansatz. [Gutowski and Reall](https://arxiv.org/abs/hep-th/0401129), Eq. (2.45) for the spinor charge. The original BPS and separability conventions and earlier work are linked in the prior version. See also [#13181](https://github.com/OpenRSI-Foundation/physics-commons/issues/13181).
