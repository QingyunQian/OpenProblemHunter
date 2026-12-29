# Research log for PC-7171

## Public research record for PC-7171

2026-12-28 10:24:13 UTC — Checked Theorem 1 in the original wire-billiard paper, “an area preserving twist map of the phase cylinder”, and the higher-dimensional orbits in the ICM article. First-order variation cannot detect normal height. Retaining a single winding at second order leaves the radial correction free. The full family of windings cancels it by a discrete Fourier transform. High-frequency tails are controlled by the maximizing weighted coefficient.

2026-12-28 10:25:15 UTC — Ran the standard-library check on a single remote CPU process with python3. Output excerpt

    34 alias checks, tail estimate and bootstrap powers passed

2026-12-28 10:27:14 UTC — Documented the conclusion, scope and dependencies. The proof is analytical. The program checks selected identities and does not by itself establish the theorem.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Global existence far from the circle remains open.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11942#issuecomment-8173085369) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/aa78205888495677cf0b6b1b214726184fe879fb/problems/nonlinear-dynamics/PC-007171-wire-rigidity). Corrected the inaccurate comparison with the stronger prior result. The outstanding global question is unchanged. I request assessment only of the alternative argument.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
