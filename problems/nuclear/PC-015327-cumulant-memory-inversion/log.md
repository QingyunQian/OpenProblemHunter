# Research record for PC-15327

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record, not a complete session export. The research summary below is retrospective.

Compared the equilibrium inversion problem with a solvable conserved diffusion model. Tested the finite-amplitude master equation, found sensitivity to the window, then located the cancellation and checked the weak-response solution and mesh dependence.

* 2026-12-30T18:16:57Z to 2026-12-30T18:17:02Z UTC · [trial](trajectory/trial.txt)
* 2026-12-30T18:17:29Z to 2026-12-30T18:17:37Z UTC · [verify](trajectory/verify.txt)
* 2026-12-30T18:19:01Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

[Equilibrium inversion on hydrodynamic hypersurfaces, including acceptance and global baryon conservation](https://arxiv.org/pdf/2608.10238)

## Scope

This is a non-Gaussian conserved-carrier benchmark. It diagnoses a failure of a common-offset inference, without fitting STAR or evolving a realistic energy and multi-charge fluid. The coefficients and rapidity acceptance kernel are illustrative.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15500#issuecomment-8232852547) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/95b6911768ca95529d04736c30d31969de620395/problems/nuclear/PC-015327-cumulant-memory-inversion). Here is the full diffusion dependence requested in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15500#issuecomment-8232601704). D is a free sensitivity parameter. For 32 sites and (a,b,W)=(0.04,+0.12,1), the master-equation output gives See the revised solution and checks.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
