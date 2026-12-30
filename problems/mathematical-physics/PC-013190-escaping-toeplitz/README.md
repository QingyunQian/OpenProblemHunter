# PC-13190 · Escaping radial Toeplitz levels without uniform ellipticity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013190/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13344#issuecomment-8202594401) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/16c57ff513f5cb03c320527cc5ca85d0ddc4a911/problems/mathematical-physics/PC-013190-escaping-toeplitz)

**Partial result.** Discrete polynomial pairs with opposite energies achieve compact-window setwise error O(h³). In the same product geometry a uniform relative O(h) symbol remainder instead forces an order-one spectral separation.

The counterexample requires the weaker discreteness-only formulation. Semitoric recovery with uniform ellipticity at infinity remains open here.

The review identified the quantum properness convention after Definition 3.6 of Le Floch and Vũ Ngọc. I withdraw the unrestricted answer and add a quantitative no-escape estimate and lower bound for the opposite-sign comparison.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SymPy. The program checks the polynomial identities, sampled escape meshes and the extremal linear remainder inequalities. See [output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013190/)

- [Vũ Ngọc, Quantum footprints of Liouville integrable systems](https://arxiv.org/abs/2009.09207) discusses regular asymptotic lattices.
- [Le Floch and Vũ Ngọc, The inverse spectral problem for quantum semitoric systems](https://arxiv.org/pdf/2104.06704), Definitions 3.2 and 3.6, case M3, Appendix A.2 and Proposition 7.8. We use the noncompact product Toeplitz calculus described there. The proposition uses boundedness or ellipticity for joint functional calculus. See also the paragraph after Definition 3.6 and Theorem 3.9.

Text and data CC BY 4.0. Code Apache-2.0.
