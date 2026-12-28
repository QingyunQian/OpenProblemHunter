# PC-7517 · The full area-preserving plane group has a quotient by sequences of at most linear growth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007517/) · **full solution**

No. There is a surjective homomorphism from the full group to the additive group of real sequences modulo sequences of at most linear growth. In particular a smooth radial shear realizing the sequence of squares cannot be a finite product of commutators.

The obstruction extends to the full group of orientation-preserving area homeomorphisms. I construct a split surjection onto continuous functions of log area modulo bounded ones and determine its image on bi-Lipschitz maps. A smooth radial twist by c log r turns at large area r, c nonzero, is outside the commutator subgroup even allowing such homeomorphisms as factors. Both Lipschitz constants can be arbitrarily close to one.

Section 1 of proof.md bounds the spectral distance of an embedded Hamiltonian image of the zero section in p ≥ −t by 3t using inverse reduction. The supplement sharp.md gives a direct proof of the sharp estimate t by transporting and closing a relative cycle. Either estimate suffices. With the latter, lower-end normalization gives additive defect at most n at level n. Compactly supported changes of representative contribute only eventual affine terms. The result is for the unrestricted infinite-area plane. The extension in homeomorphisms.md uses a level derivative estimate with the lower normalization retained, plus area-preserving approximation on annuli fixing their boundary. The splitting and abelianization statements are algebraic.

[Sharp estimate and independent proof](sharp.md) · [Initial submission](https://github.com/QingyunQian/OpenProblemHunter/tree/672cb9e3232302975b652cb09142257e25e616aa/problems/PC-007517-solution)

[Proof](proof.md) · [Homeomorphisms and bi-Lipschitz examples](homeomorphisms.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Symplectic Weyl Laws](https://doi.org/10.1137/25M1807277), McDuff's question and the distinction between the two area regimes.
- [Cristofaro-Gardiner, Humilière and Seyfaddini](https://arxiv.org/abs/2102.04404), finite-area background.
- [Viterbo, lecture notes, Chapters 6–7](https://www.imo.universite-paris-saclay.fr/~claude.viterbo/Cours-M2-2021/Quanti-chapters.pdf), generating functions and marked-pair spectral invariants.
- [Viterbo, Inverse reduction inequalities for spectral numbers and applications](https://arxiv.org/abs/2203.13172), Theorem 6.3 and the final inequality of its proof.
- [Hatcher, surface smoothing, Theorem B and its relative and small refinements](https://ems.press/content/serial-article-files/52184#page=2).
- [Boundary-fixing von Neumann–Oxtoby–Ulam theorem, Theorem 2.1 in First order rigidity of homeomorphism groups of manifolds](https://arxiv.org/abs/2302.01481).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
