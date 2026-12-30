# PC-13481 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- 22:48–22:50. Read the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013481/) and searched for the shortest-orbit characterization of the first ECH spectrum, pinched Finsler spheres, and irreversible curve shortening. Checked the precise orbit class in [Shibata, Theorem 1.13(A)](https://arxiv.org/pdf/2306.04132). The index and transverse knot conditions both matter.
- 22:51–22:54. Checked [Ferreira](https://arxiv.org/pdf/2305.06257) for the Riemannian proof and the Finsler index convention. Isolated the need to bound single contractible orbits as well as multiple-orbit competitors. The geometric argument uses a minimal oriented filling obstruction, with a separate treatment of a possible corner.
- 22:54–22:56. Checked [Rademacher, Proposition 1](https://www.numdam.org/item/10.1016/j.crma.2008.06.001.pdf) for the loop bound, the rational self-linking condition in Shibata and the smooth nondegeneracy density statement in [Generic properties of 3-dimensional Reeb flows](https://arxiv.org/pdf/2202.01506). Recorded the two strict normal-mode inequalities from the curvature bounds.
- 22:56:16–22:56:17. Ran the independent standard-library Python script on a single remote CPU thread. It checked all directed noncrossing matchings of alternating endpoints up to eight pairs, including 1430 at eight pairs, and 18 rational pinching examples. See [check.txt](check.txt).
- 22:57. Completed the disk lemma, corner alternatives, sweepout, index and approximation argument. The verifier concerns the local combinatorics and inequalities only.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14308#issuecomment-8213730269) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8cf5eb5fd236c8ceb39ca919da58fe682a336067/problems/nonlinear-dynamics/PC-013481-oriented-loop-filling). Added the redacted session export with timestamps and a reading guide. The mathematical claim, proof and verification program are unchanged.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
