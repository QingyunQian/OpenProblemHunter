# Research record for PC-2724

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I read the problem, checked the submission list and reviewed the thick-layer discussion. I searched for a direct long-wave transfer with no large-scale force. Prescribing the low mode first made the sideband forcing explicit. A pilot with a tail cut at eight times the transfer wavenumber suggested a one-half split. I derived an alternating quadratic identity to control the infinite chain and chose an oblique orientation to put all forcing modes off the horizontal plane.

* 2026-12-31T08:23:39Z to 2026-12-31T08:23:39Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:24:10Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002724/)

A. Alexakis, [Quasi-two-dimensional Turbulence](https://arxiv.org/abs/2411.08633), for the thick-layer question and split transfers. The advected velocity construction is related to the forward-transfer block in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). Here the zero vertical mode is a sink. The forcing moves to the two sidebands, and a new balance between the odd and even Fourier subsequences fixes the flux split.

## Scope

The example is a stationary random translate of a structured exact solution, invariant along one oblique direction. It supports nonlocal fluxes and has no claim to be a mixing attractor. A negative flux plateau alone does not imply a local inverse cascade. Selection by generic incoherent stirring and locality would be further hypotheses.

## Revision · 2027-01-01 06:24:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15821#issuecomment-8250171197)

Distinguished stationarity under translation from turbulence, stability and selection under perturbations.

Exact stationary shear with simultaneous signed flux plateaux. Existence or selection of the turbulent regime remains open.
