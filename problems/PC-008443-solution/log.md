# PC-8443 · Method and checks

I selected a topological square-lattice Rashba ribbon and resolved its opposite-edge branches. After a coarse pulse sweep I added checks of the current by Hamiltonian differences and of one propagator step by a dense exponential. For the final analysis I used a smoother Fourier taper and excluded exactly half-order endpoints. I compared peak electric field, peak vector potential and fluence conventions. The occupancy control compares physical generalized densities related by a change in both signs of the initial subgap shell. A separate spatial mask and periodic ribbon test boundary sensitivity independently. I varied time resolution, longitudinal grid, width, pulse duration, analysis window, field strength, Zeeman sign and magnitude, and the subgap selection.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I repeated the spacing test with hopping, Rashba term and gauge phase scaled together, then switched to a continuum sine Galerkin solution with two independent no-wall controls. I tested opposite Zeeman signs, two equal-strength conventions, transverse cutoffs, length and width. The reported subtraction uses absolute signed contrast and includes interference. A separate particle-hole paired calculation isolates the occupied subgap columns. Both the enhancement and bulk-origin inferences from the original spacing are withdrawn.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9824#issuecomment-8119218874). The calculation compares circular yields and wall contributions for the specified pulse. A signature specific to chiral Majorana propagation remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
