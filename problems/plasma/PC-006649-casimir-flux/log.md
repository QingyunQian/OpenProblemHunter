# Research log for PC-6649

## Public research record for PC-6649

2026-12-28 10:20:06 UTC — Reviewed Appendix A, in particular the phrase “injection of those invariants by the source at all scales”, and checked the related acceleration model in arXiv:1702.07419. A fixed-time smooth-field limit does not exhibit nonzero loss. Keeping the collision floor while the observation interval grows resolves this obstruction. The calculation uses the full relative functional so the source and transfer are separately defined.

2026-12-28 10:20:32 UTC — Ran the standard-library check on a single remote CPU process with python3. Output excerpt

    clock and plateau scaling checks passed: 3000

2026-12-28 10:22:12 UTC — Documented the conclusion, scope and dependencies. The proof is analytical. The program checks selected identities and does not by itself establish the theorem.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This resolves the existence questions in the stated slow-heating regime, with the flux normalization and initial-data family explicit. It does not assert universality for all orders of limits or an instantaneous plateau.
