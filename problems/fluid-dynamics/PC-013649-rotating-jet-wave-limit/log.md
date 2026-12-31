# Research record for PC-13649

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I read the official finite-time suggestion and the wave-condensate paper. I chose a symmetry that preserves nonzero streamwise wavevector while keeping the vertical mean one-dimensional. A sheared carrier avoids large advection residuals. I averaged the rotating polarization and selected the amplitude to produce positive integrated jet work. A preliminary periodic quadrature checked its magnitude. The final verifier evolves the two-dimensional polarization system independently.

* 2026-12-31T08:31:22Z to 2026-12-31T08:31:24Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:31:48Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

S. Gomé and A. Frishman, [Waves maintain large-scale 2D flows in rotating turbulence and cause their demise](https://arxiv.org/abs/2509.18323), for the wave-to-condensate mechanism and the quasilinear setting. Here a deterministic packet permits explicit error bounds and a calculation of the limiting work.

## Scope

This is an existence result for well-prepared waves and prescribed time-dependent forcing. The mean equation is resolved on the scale of its first change, over order-one times containing increasingly many inertial periods. It does not give order-one jet evolution on the much longer viscous time, or a statistical closure for arbitrary turbulent forcing.
