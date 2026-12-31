# Research log for PC-91638

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Two independent tests use the finite spatial window in different ways. One confines nonzero generalized weights of the stable abelian ideal, and one confines the interacting matter runs of a physically diagonal grading. The two tests are sufficient conditions for tractability and leave unrestricted hardness open.

## Verification

Checked the normal-order signs on the unit and one-forms. On the quotient by the stable term the adjoint is nilpotent, so a nonzero coordinate in a candidate weight forces its simultaneous generalized eigenspace back into the stable term. The restricted product traces are checked separately before applying Cartan's criterion. With diagonal grading a fifth consecutive matter site would put the middle one beyond every grading mode. A nonzero matter bracket cannot output either input. For the exact sign comparisons the gap argument applies to rational dyadics only, after the quadratic irrational is removed.

## Scope

Neither regime is imposed in the question. The result rules out hardness reductions confined to either regime unless QMA₁ is contained in P. The general three-mode hardness question stays open. The algorithm decides vanishing, without an estimate of the smallest positive eigenvalue.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998)

[1] Wang, [The Fermionic Cohomology Problem Is QMA₁-Complete on a Line, v2](https://arxiv.org/abs/2612.00956v2), especially Section 8.2, equations (31)–(32), Section 10 and Appendix F.4.2. [Problem #15998](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998).

[2] Dixmier, [Cohomologie des algèbres de Lie nilpotentes](http://acta.bibl.u-szeged.hu/13787/), Acta Sci. Math. (Szeged) 16 (1955), 246–250, cited in [1] for the nilpotent case. Cagliero and Tirao, [Total cohomology of solvable Lie algebras and linear deformations](https://arxiv.org/abs/1403.4083), for context.

[3] [Lie algebra notes](https://www.maths.tcd.ie/~mozgovoy/data/notes_LieAlg_2019.pdf), Cartan solvability criterion and Lie’s triangularization theorem. For a different cohomology model see Aldi, Gharibian and Rudolph, [Lie Algebra Cohomology and the Quantum Satisfiability Problem](https://arxiv.org/abs/2612.20269).
