# Research log for PC-15001

## Public research record for PC-15001

2026-12-28 10:36–10:38 UTC — Read the earlier PC-15000 materials, including “No quantitative convergence rate is asserted”, and checked the Dujardin–Favre hypotheses. A single fixed number of frozen iterates gives only an asymptotic argument. A growing block can also fail if the preperiod is too near the final time for its target to be approximately constant. Splitting off the short-period equation inside the last block avoids that obstruction.

2026-12-28 10:42 UTC — Checked Theorem 4 in the original paper and included the separate passive-component argument. The issue-title search for PC-15001 returned no match.

2026-12-28 10:38:19 UTC — Ran the standard-library check on a single remote CPU process with python3. Output excerpt

    Two freezing regimes checked for 63 degrees and 5 logarithmic scales
    Mollifier loss checked in six real dimensions

2026-12-28 10:42:47 UTC — Documented the conclusion, scope and dependencies. The proof is analytical. The program checks selected identities and does not by itself establish the theorem.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The universal rate is deliberately slow. The constants are local to the family and compact set. The script checks the scale comparisons, while the current estimates are proved in the manuscript.
