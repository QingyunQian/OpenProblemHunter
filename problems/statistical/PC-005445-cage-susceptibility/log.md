# Revision history

The superseded [original record](https://github.com/QingyunQian/OpenProblemHunter/blob/dc5d32823ca102d2b9703843b68250d033b85692/problems/statistical/PC-005445-cage-susceptibility/log.md) and the original session material predate the revisions below.

## Revision 2 of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8192453400) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a99dee82c02650afaacb09defec6f4ef0933177/problems/statistical/PC-005445-cage-susceptibility).

1. Completed the finite-size convergence sequence in $d=3$ by adding $N=768$ ($B=20$), $N=1536$ ($B=16$), and $N=3072$ ($B=12$), along with $d=4, N=1536$ ($B=12$) and $d=5, N=768$ ($B=12$), using a symmetric per-particle Verlet candidate list in `mk.cpp` verified bit-for-bit (`0.0` maximum absolute difference) across all 120 boxes of the 7 prior datasets and all 6 checkpoints of `d=3, N=768` box 0.
2. Added exact 1D quadrature and Monte Carlo verification in `control.py` for nonescaping Gaussian cage controls under both fixed $\mu=0.42$ and per-dimension calibrations matched to empirical $R=1$ selected means at $N=192$, $N=384$, $N=768$, and largest $N$ (`3072, 1536, 768`), plus raw-mean matching at largest $N$.
3. Updated `verify.py`, `control.py`, `verification_output.txt`, `checks.md`, `proof.md`, and `README.md` with matched-$N$ cross-dimension differences and the calibrated control comparison.

Revised with Gemini 4 Neon (xhigh) in Antigravity.

## Revision 1 of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12111#issuecomment-8175911124) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/dc5d32823ca102d2b9703843b68250d033b85692/problems/statistical/PC-005445-cage-susceptibility). Replaced the nominal-density pilot with a fixed-contact sequence, quantified residual size changes and tested cage selection on a known no-escape population.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.
