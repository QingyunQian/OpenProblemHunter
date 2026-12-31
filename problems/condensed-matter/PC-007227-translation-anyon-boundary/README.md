# PC-7227 · Realizing odd-order anyon theories with both primitive translations intact

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical realization and phase invariance of nondegenerate braided fusion theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-007227/)

**Partial result**

Every odd-order nondegenerate pointlike braided fusion theory in two dimensions admits a gapped bosonic boundary realization with its original translation module. The complete invariant is the finite metric group with its ordered pair of commuting translation isometries. Coarsening is used only in the proof. For example an anisotropic order-nine theory admits a primitive translation of order four and has no charge–flux splitting.

This proves sufficiency in the indicated sector, including twisted statistics. Invariance refers to identification of superselection sectors and their braiding by translation-intertwining maps. I do not infer uniqueness for phase equivalence that can discard translations, or a microscopic theorem for arbitrary higher-dimensional phases.

## Reproduction

Run python3 verify.py with the standard library. It checks the quadratic form, all braidings, orthogonality of the finite Fourier matrix via character counts, absence of an isotropic charge and the two primitive translations of an order-nine example.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007227/)

[1] [Algebraic theory of abelian fractons and beyond](https://arxiv.org/pdf/2610.40596), Theorem 7.21, Corollary 8.21 and Lemma I.5.

[2] Walker and Wang, [(3+1)-TQFTs and Topological Insulators](https://arxiv.org/abs/1104.2632), and [Three-dimensional topological lattice models with surface anyons](https://arxiv.org/abs/1208.5128), especially the modular case and Appendix A.

[3] [Complete characterization of translation-invariant CSS codes by their fusion theories](https://arxiv.org/abs/2612.19382) for the untwisted case addressed by the existing card discussion.

[Discussion of the untwisted case](https://github.com/OpenRSI-Foundation/physics-commons/issues/7649) concerns a different realization regime.
