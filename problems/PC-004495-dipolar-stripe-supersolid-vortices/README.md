# PC-4495 · Finite-box and grid checks for vortex dynamics in a dipolar stripe model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #3130](https://github.com/OpenRSI-Foundation/physics-commons/issues/3130) · partial result · [Revised statement and proof](proof.md)

For 6 and 8 stripes at 16 and 20 points per period the obstacle at speed 0.5 gave 14 vortices at 1.65 versus 2 at 1.55 on all four grids. The ridge-straddling configuration at 1.68 remained nonempty through time 42, while the 1.55 controls were first empty at 37 or 38.5. The same-trough control was still nonempty at 30 in the 10-stripe test.

## Changes after review

The 33-fold and 3.4-fold ratios are withdrawn. The sevenfold count is protocol-specific. No infinite lifetime or thermodynamic limit is inferred. Leggett-bound saturation for one-dimensional modulation is credited to Chauveau et al. The original solver is retained for function imports only.

## Reproduction

Use the commands and settings in proof.md. The raw logs and summary.csv provide the new box, grid and time-step evidence. The archived solver’s earlier headline conclusions are superseded.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/39239f3f21145e12cc1b8d2d095a49786ad1f867/problems/PC-004495-dipolar-stripe-supersolid-vortices) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
