# PC-13479 · A curvature and cylinder parity criterion, with a single count per minimizing link in the nondegenerate case

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013479/) · **full solution**

Use one fixed incoming mode, the second negative Dirac eigenline in the blown-up round reference data. At the contact end restrict to irreducibles by a curvature integral. Equality is detected by whether the column of mod-two counts on an interpolating cylinder is outside the column space of the autonomous trajectory counts. For a nondegenerate form the test reduces after local flattening to an odd count for at least one minimizing link surviving a linking and index filter. For a degenerate form use a fixed threshold at the original least action and strictly smaller approximations.

For nondegenerate forms I also give a three-dimensional test at the minimizing links. Solve a projected surface equation with an exactness condition. Fill the boundary tori of its circle families on the slopes with zero end winding. The bit is a triple cup product of the induced double-cover class, summed separately for each link. In genus zero with odd end indices, existence of one surface suffices. In particular an ordinary one-ended disk is excluded, and the annulus version has a difference-of-turns test modulo four.

This is a gauge-theoretic geometric criterion. It has no point constraint and needs no ECH input to run. The proof uses the filtered Taubes comparison. Solving elliptic equations and the usual sufficiently-large parameter are part of the criterion, with no claim of a numerical stopping bound. The checks include both spheroid regimes and a separate thin-waist obstruction. The new surfaces.md gives the nondegenerate criterion independently of the gauge equations. It need not impose an interior point constraint. It includes a compactness check for the end data and an intersection argument for the existence-only case.

[Proof](proof.md) · [Surface and monodromy criterion](surfaces.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Ferreira, arXiv:2305.06257](https://arxiv.org/abs/2305.06257), Question 1, Theorems 1.11, 2.2 and 2.3 and the dumbbell example.
- [Hutchings–Taubes, Proof of the Arnold chord conjecture in three dimensions II](https://arxiv.org/abs/1111.3324), Sections 2–3, in particular (2.13)–(2.17), (3.3), (3.12)–(3.15).
- [Lin, Lectures on monopole Floer homology](https://arxiv.org/abs/1605.03140), Sections 2–5, the hat matrix following (22).
- [Hutchings, Quantitative embedded contact homology](https://arxiv.org/abs/1005.2260), Proposition 4.7, and [Lecture notes on embedded contact homology](https://arxiv.org/abs/1303.5789), Section 3.
- [Ferreira–Ramos–Vicente, arXiv:2301.08528](https://arxiv.org/abs/2301.08528), Propositions 1.10(b) and 3.2.
- [Hutchings, Lecture notes on embedded contact homology](https://arxiv.org/abs/1303.5789), Proposition 3.7, the positive partitions, Lemmas 5.5 and 5.12.
- [Hutchings, The embedded contact homology index revisited](https://arxiv.org/abs/0805.1240), Definition 2.12.
- [Bourgeois, Eliashberg, Hofer, Wysocki and Zehnder, Compactness results in Symplectic Field Theory](https://arxiv.org/abs/math/0308183), Theorem 10.1.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
