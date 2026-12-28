# Work log for PC-4502

The pinched safe-subspace identity leaves unsafe outputs uncontrolled. Deleting all checks touching the coupling from each witness makes the complement invariant. Using the relative form bound before the recursion avoids any extensive small-norm assumption.

On a remote CPU, `python3 verify.py` checked all 127 forced subsets and 470 eigenstate inequalities for seven spins with overlapping noncommuting perturbations. This finite example tests the projected estimate only. The asymptotic application uses the cited theorem. The min-max trace bound is checked separately against the rank-two syndrome multiplicity, with the two lowest eigenvalues handled before using the gap.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10809#issuecomment-8142781749). The thermal estimate is conditional on the generator. Existence of a nontrivial strictly local Gibbs-preserving bath for generic noncommuting perturbations remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
