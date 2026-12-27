# PC-10471 · Two-block obstructions to a fourth basis and an isolation radius for Pauli triples

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10471) · partial result

Let $q=p^n$ for any odd prime. In dimension $2q$ I rule out even a single common unbiased column for two mutually unbiased paired bases together with the coordinate basis, within a two-block class. Entries in each block can be signed roots of arbitrary $p$-power order, with an unrestricted relative phase. The first basis uses a common relative phase across its pairs. The second may vary it column by column. For $p=3,5\bmod8$ it suffices to prescribe just two sign-related columns, with more general within-block entries. Separately, the standard $X,Z,XZ$ triple in every squarefree dimension has an explicit positive isolation radius modulo equivalences, with no restriction on phases.

This excludes extensions of the standard product construction within the indicated phase class, including some entangled candidates. The quantitative rigidity result also constrains perturbative searches with arbitrary entries.

The existence question for an unrestricted fourth basis in some dimension twice an odd prime at least five remains open. Isolation does not exclude an extension at the isolated triple itself.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. The verifier runs with the Python standard library on one CPU core. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution in the Commons index or in all-state searches for PC-10471 and PC-010471. Earlier work gives stronger restrictions for particular dimension-ten configurations. The new obstructions use a common formulation for infinitely many dimensions, with explicit entry restrictions.

[McNulty and Weigert's review](https://arxiv.org/abs/2410.23997), [unequal-prime entangled triples](https://arxiv.org/abs/2611.18232), [dimension-ten restrictions](https://arxiv.org/abs/2611.21188), [topological work in dimension six](https://arxiv.org/abs/2611.06917). Detailed scope and background are in sources.md.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
