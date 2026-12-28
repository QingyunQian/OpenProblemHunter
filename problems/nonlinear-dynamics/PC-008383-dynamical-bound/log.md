# Research log for PC-8383

## Public research record for PC-8383

2026-12-28 10:43–10:45 UTC — Read the winding-class and four-period results, including “for every convex quadrilateral” in Theorem 5.2 of the 2017 source. The polygon of a word of distinct tables need not be convex. A continuation from infinity would also miss bounded admissible components. The proof instead selects a boundary arc at the last strict inclusion and propagates its signed normal distance.

2026-12-28 10:45:41 UTC — Ran the standard-library check on a single remote CPU process with python3. Output excerpt

    Symplectic transport and incident/outgoing tangent jets passed: 234

2026-12-28 10:46:01 UTC — Documented the conclusion, scope and dependencies. The proof is analytical. The program checks selected identities and does not by itself establish the theorem.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The final continuation step uses analyticity. The general smooth case and vanishing curvature are open.
