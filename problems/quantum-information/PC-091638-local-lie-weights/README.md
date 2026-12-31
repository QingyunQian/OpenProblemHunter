# PC-91638 · Two polynomial-time regimes for fermionic cohomology on three consecutive modes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is finding a supersymmetric zero mode still quantum-computationally hard when the supercharge acts on three consecutive fermionic modes?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/)

**Partial result**

The cubic charge defines a twisted Lie differential. If the stable term of the lower central series is abelian, a local generalized-weight test and a bounded-width dynamic program decide all zero-mode degrees in deterministic polynomial time. The algebraic promise itself can be tested in polynomial time, even for binary-encoded dyadic exponents. Separately, diagonal grading by physical modes with nonzero weights on every other mode splits the width-three matter brackets into runs of size at most four. This covers the nonabelian matter construction of Wang Eq. (32) whenever it fits this window.

Neither regime is imposed in the question. The result rules out hardness reductions confined to either regime unless QMA₁ is contained in P. The general three-mode hardness question stays open. The algorithm decides vanishing, without an estimate of the smallest positive eigenvalue.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998)

[1] Wang, [The Fermionic Cohomology Problem Is QMA₁-Complete on a Line, v2](https://arxiv.org/abs/2612.00956v2), especially Section 8.2, equations (31)–(32), Section 10 and Appendix F.4.2. [Problem #15998](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998).

[2] Dixmier, [Cohomologie des algèbres de Lie nilpotentes](http://acta.bibl.u-szeged.hu/13787/), Acta Sci. Math. (Szeged) 16 (1955), 246–250, cited in [1] for the nilpotent case. Cagliero and Tirao, [Total cohomology of solvable Lie algebras and linear deformations](https://arxiv.org/abs/1403.4083), for context.

[3] [Lie algebra notes](https://www.maths.tcd.ie/~mozgovoy/data/notes_LieAlg_2019.pdf), Cartan solvability criterion and Lie’s triangularization theorem. For a different cohomology model see Aldi, Gharibian and Rudolph, [Lie Algebra Cohomology and the Quantum Satisfiability Problem](https://arxiv.org/abs/2612.20269).
