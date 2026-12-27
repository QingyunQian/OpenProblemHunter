# PC-7517 · The full area-preserving plane group has a quotient by sequences of at most linear growth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007517/) · **full solution**

No. There is a surjective homomorphism from the full group to the additive group of real sequences modulo sequences of at most linear growth. In particular a smooth radial shear realizing the sequence of squares cannot be a finite product of commutators.

Section 1 of proof.md bounds the spectral distance of an embedded Hamiltonian image of the zero section in p ≥ −t by 3t using inverse reduction. The supplement sharp.md gives a direct proof of the sharp estimate t by transporting and closing a relative cycle. Either estimate suffices. With the latter, lower-end normalization gives additive defect at most n at level n. Compactly supported changes of representative contribute only eventual affine terms. The result is for the unrestricted infinite-area plane.

[Sharp estimate and independent proof](sharp.md) · [Initial submission](https://github.com/QingyunQian/OpenProblemHunter/tree/672cb9e3232302975b652cb09142257e25e616aa/problems/PC-007517-solution)

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Symplectic Weyl Laws](https://doi.org/10.1137/25M1807277), McDuff's question and the distinction between the two area regimes.
- [Cristofaro-Gardiner, Humilière and Seyfaddini](https://arxiv.org/abs/2102.04404), finite-area background.
- [Viterbo, lecture notes, Chapters 6–7](https://www.imo.universite-paris-saclay.fr/~claude.viterbo/Cours-M2-2021/Quanti-chapters.pdf), generating functions and marked-pair spectral invariants.
- [Viterbo, Inverse reduction inequalities for spectral numbers and applications](https://arxiv.org/abs/2203.13172), Theorem 6.3 and the final inequality of its proof.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
