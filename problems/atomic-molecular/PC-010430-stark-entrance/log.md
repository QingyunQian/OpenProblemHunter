# PC-10430 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 21:37–21:39 UTC. Rechecked the question, the requirements on parity and the complete curvature, and the possibility of a long-range coherent collision.
* 2026-12-29 21:40–21:45 UTC. Consulted the NIST parent symmetry, hydrogen levels and radiative data. Checked the complete-basis discussion of Tao et al. Read Takatsuka's Fig. 14 discussion at 21:52 UTC and searched for existing calculations of this specific collision.
* 2026-12-29 21:46–21:51 UTC. Set up a single-thread remote PySCF calculation. Optimized the planar ionic geometry at UHF/6-31G*. A first small-displacement calculation missed the charge-sum tolerance, and a tighter SCF test did not converge for one displaced geometry.
* 2026-12-29 21:52–21:54 UTC. Tested the hydrogen radial basis, direct nuclear force and integrated impulse. The first 15-state result differed visibly from the enlarged calculations. At 49 and 72 states the polar impulses were close, while individual force samples remained more sensitive.
* 2026-12-29 21:56–21:58 UTC. Repeated the electronic response with stored two-electron integrals and larger opposing displacement steps. Both steps and a second basis passed the charge-sum test. Extended the atomic calculation to the circulating state, high angular orders and the spectroscopic sensitivity check.
* 2026-12-29 21:59 UTC. The independent finite-molecule potential and finite-field checks passed. The effective deformation charge at closest approach increased by about 4 percent relative to the uniform-field response.
* 2026-12-29 21:59–22:04 UTC. Propagated up to 108 electronic functions and added the separate momentum residual, basis variation and varying molecular drive. Checked both charge preparations and the captured output. The final two nuclear impulse changes were below four parts per million at the last basis enlargement.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14269#issuecomment-8211026390) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/ceb782b7f904b22f914caf97f399d7fd31569ba4/problems/atomic-molecular/PC-010430-stark-entrance). The reviewer identified a lower branch. I independently follow it with UHF internal stability checks, recompute the charge center, normal mode and driven motion and withdraw the original molecular estimates and the claim of a full solution.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
