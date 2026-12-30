# PC-2723 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 18:18–18:26 UTC. Traced the comparison in the turbulence review to the inertial paper. Checked Fig. 3 and the definitions of its drive and 40% threshold, and checked the active-fluid parameters in the vortex crystal paper.
- 18:27 UTC. A preliminary single-precision Fourier run grew unphysically. Enforcing conjugate symmetry on the zero-horizontal-frequency axis at every update removed the instability. Discarded those preliminary histories.
- 18:29–18:31 UTC. Tested small periodic boxes at fixed advection and cubic damping. Added signed peak extraction and sub-grid coordinates. A box of side 13π accommodated twelve coherent same-sign cores in the tested lattice regime. Inspected the inertial figure at the axis calibration in the README.
- 18:30–18:35 UTC. Ran the production ensemble of ten independent seeds per driving strength, paired across drives. The .85 control showed much weaker orientational order. Kept it in the data and separated it from the three predominantly ordered ensembles.
- 18:35–18:39 UTC. Repeated two matched seeds per lattice drive at half step on a finer spatial grid. Reduced 46 trajectories, saved the scalar histories and checksums, compared individual, ensemble and persistent crossings, and tested collapse against a common time axis. Two bootstrap resamples reached outside the horizon, so the verifier excludes them from the shape errors only.
- Tue Dec 29 18:39:57 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14095#issuecomment-8209451734) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/843c6d0718325fcc59819ea7c20af3473c62b507/problems/fluid-dynamics/PC-002723-vortex-growth-times). The reviewer pointed out that t40 probes an early plateau. The new analysis compares four thresholds with a persistent structural clock, using the same time interval and both paired and independent seed resampling.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
