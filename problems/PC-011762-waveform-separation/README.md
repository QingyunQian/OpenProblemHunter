# PC-11762 · Directional separation certificates for gravitational-wave microlensing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons #3262](https://github.com/OpenRSI-Foundation/physics-commons/issues/3262) · partial result · [Revised statement and proof](proof.md)

For $L$ trials, $K$ alternative and $M$ null covers, a directed support gap at least $z_{\alpha/(LK)}+z_{\beta/M}$ against each null cover suffices for Gaussian familywise size $\alpha$ and miss probability at most $\beta$. For disjoint compact convex covers, closest points attain the largest such directional gap. Overlap of covering balls can defeat the ball certificate even when singleton signals are asymptotically separable.

## Changes after review

The singleton example has distance $0.015\rho$ and combined cover radius $0.02\rho$, with optimal power tending to one. Only an actual common admissible waveform makes the equal-law argument apply there. The simplified ET-D example is illustrative. Real bank coverage and matched catalogue calibration remain to be established.

## Reproduction

Run python3 check.py for the original illustrative benchmark in replay.txt. The new support-function result is analytic.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/0b2120dd0338cae4b1a8880841bc308e679632aa/problems/PC-011762-waveform-separation) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
