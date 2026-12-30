# Research record for PC-9269

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record, not a complete session export. The research summary below is retrospective.

Search included TTSH active turbulence, tracer diffusion, multiscaling and streaks. The first short simulation overflowed. Reducing the step and then reprojecting alone did not resolve it. The final solver restores Hermitian symmetry explicitly and keeps the reduced step. The grid and proj output files record failed experiments with dns.py and projected.py. Only real0/1/4/5 with fluid.py feed the analysis. The first two cases were inspected while the rest were running. The complete check waited for all six.

* 2026-12-30T16:42:44Z to 2026-12-30T16:43:29Z UTC · [trial](trajectory/trial.txt)
* 2026-12-30T16:44:09Z to end unrecorded UTC · [grid1](trajectory/grid1.txt)
* 2026-12-30T16:44:09Z to end unrecorded UTC · [grid5](trajectory/grid5.txt)
* 2026-12-30T16:44:09Z to end unrecorded UTC · [grid0](trajectory/grid0.txt)
* 2026-12-30T16:44:09Z to end unrecorded UTC · [grid4](trajectory/grid4.txt)
* 2026-12-30T16:47:57Z to end unrecorded UTC · [proj0](trajectory/proj0.txt)
* 2026-12-30T16:47:57Z to end unrecorded UTC · [proj5](trajectory/proj5.txt)
* 2026-12-30T16:47:57Z to end unrecorded UTC · [proj4](trajectory/proj4.txt)
* 2026-12-30T16:47:57Z to end unrecorded UTC · [proj1](trajectory/proj1.txt)
* 2026-12-30T16:52:13Z to 2026-12-30T17:12:06Z UTC · [real4](trajectory/real4.txt)
* 2026-12-30T16:52:13Z to 2026-12-30T17:06:55Z UTC · [real1](trajectory/real1.txt)
* 2026-12-30T16:52:13Z to 2026-12-30T17:15:18Z UTC · [real5](trajectory/real5.txt)
* 2026-12-30T16:52:13Z to 2026-12-30T17:03:44Z UTC · [real0](trajectory/real0.txt)
* 2026-12-30T17:03:40Z to 2026-12-30T17:03:42Z UTC · [measure](trajectory/measure.txt)
* 2026-12-30T17:08:09Z to 2026-12-30T17:15:20Z UTC · [verify](trajectory/verify.txt)
* 2026-12-30T17:16:59Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009269/)

[Simulation scales and Lagrangian intermittency](https://arxiv.org/pdf/2408.06950), [advection convention in the earlier challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/12328).

## Scope

Finite-domain numerical test of one residence model. It does not rule out a more general shared origin or establish universal exponents.
