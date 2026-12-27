# Work log for PC-4502

The pinched safe-subspace identity leaves unsafe outputs uncontrolled. Deleting all checks touching the coupling from each witness makes the complement invariant. Using the relative form bound before the recursion avoids any extensive small-norm assumption.

On a remote CPU, `python3 verify.py` checked all 127 forced subsets and 470 eigenstate inequalities for seven spins with overlapping noncommuting perturbations. This finite example tests the projected estimate only. The asymptotic application uses the cited theorem. The min-max trace bound is checked separately against the rank-two syndrome multiplicity, with the two lowest eigenvalues handled before using the gap.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
