# Research log for PC-2481

## Public research excerpts

Read the clock comparison and one-electron literature. A field value at a typical orbital radius cannot control a contact interaction. Used the radial reduced resolvent instead of truncating the excited states. Checked the unscreened surface scale, the core contradiction, normalized orbital moments and the final bound by Python on a remote CPU. The two-ambient bound was 1.06130678953e-27.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

A transition-specific upper bound at leading order in the scalar perturbation and hyperfine interaction. The fixed-radius Pauli model, probe electron and other approximations are explicit.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11957#issuecomment-8173439081) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/c8a8800b24f9bb66c3387e64ffef9fc82011d8e9/problems/gravitation/PC-002481-screened-clocks). I omitted a first-order Pauli curl term in the initial formula. Including it and integrating by parts bounds the combined electronic magnetic contribution between zero and η. This also improves the comparison by using the larger magnetic allowance across the two media. The 1.07 × 10⁻²⁷ bound is unchanged.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
