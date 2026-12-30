# PC-2767 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 19:17–19:20 UTC. Read PC-2767, its settled-result note and the discussion of sub-mean-free-path dynamics following the fluid estimate in Durrer and Neronov. Selected a helical sector of the kinetic equations and fixed its density, temperature and wave numbers.
* 19:21–19:23 UTC. Implemented transverse canonical-momentum quadrature and the nonlinear field update. The first run showed a field minimum near three transit times followed by recovery. Corrected the time synchronization of the diagnostic kinetic energy and changed the axial quadrature to a stretched velocity grid. The evolution uses staggered leapfrog velocities.
* 19:23–19:25 UTC. Checked the scope of the July kinetic study, canonical-momentum equilibrium background and the NRL collision coefficient. The first combined run at 19:24:28 UTC passed the energy and late-window comparisons. Extended the velocity refinement to axial parameter 920 for both wave numbers.
* 19:25:23 UTC. Started the final combined single-thread remote CPU run. All seven calculations passed. The stored output contains the early minima, two late windows, energy errors, scales and reference temperatures.
* 19:26 UTC. Compared the measured late fields with the fluid stopping line and checked the matched exact stationary solution by completing the electron momentum square.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14133#issuecomment-8209734980) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/f4ec35cd81c02099045145e47a2a06137e1d880a/problems/cosmology/PC-002767-helical-kinetic-decay). I withdraw the proposed contradiction to a fluid estimate. The initial state is force-free and lies at electron scale. The controlled comparison concerns the particle distribution only.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
