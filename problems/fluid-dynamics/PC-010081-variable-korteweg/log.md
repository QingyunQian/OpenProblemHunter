# Research log for PC-10081

## Public research record for PC-10081

2026-12-28 08:02:40 UTC — Checked Theorems 3.1 and 1.1 in the first two references, including “Fix m, σ > 0” and the irrotational potential form. The constant-dispersion rescaling on its own fails to demonstrate a genuinely variable symbol. A direct perturbation argument uniform in the whole sequence of growing times also lacks a uniform smallness radius. The proof uses a separate open neighborhood for each finite target, followed by a Baire intersection in the fixed-jet space.

2026-12-28 08:03:53 UTC — Ran the standard-library check on a single remote CPU process with python3. Output excerpt

    Capillarity identity and weighted divergence identity passed: 56

2026-12-28 08:05:24 UTC — Documented the conclusion, scope and dependencies. The proof is analytical. The program checks selected identities and does not by itself establish the theorem.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Genericity is relative to the fixed infinite jet. Laws with prescribed nonflat jet remain open.
