# PC-14738 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 19:17–19:21 UTC. Read PC-14738 and the listed magnetic-track and UV-kernel results.
* 19:34–19:37 UTC. Checked the magnetic tracking and observed speeds in the Chouliaras, Li and Chen papers and the analytic twisted-field construction by Wyper and Pontin. Separated the geometric center from a fixed source label in a two-slab field.
* 19:37–19:38 UTC. Implemented independent field-line integration and integrated partial-time voltages, including the change of the rope center. Compared a finite-difference voltage gradient at the final boundary to derivatives of the mapping.
* 19:38:05 UTC. Single-thread remote calculation passed. A center moved at 170 km/s while the coincident fixed label moved tangentially at 20 km/s. In a second check the local contribution reversed the sign. The calculations are magnetic and kinematic checks, without synthetic radiative transfer or a flare-specific fit.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14145#issuecomment-8209743616) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/6cbf68a416c9c9983575ee6265e7c8985c411797/problems/plasma/PC-014738-ribbon-motion-decomposition). Previous work tracked spiral footprints and reported UV speeds and intervals. This gives a label-resolved velocity and voltage decomposition, a flux-weighted compensation test and explicit examples where center drift misrepresents the sign or size of slip. A compactly supported area-preserving variation now demonstrates nonuniqueness even with exterior agreement.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
