# Research record for PC-13649

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

I read the official finite-time suggestion and the wave-condensate paper. I chose a symmetry that preserves nonzero streamwise wavevector while keeping the vertical mean one-dimensional. A sheared carrier avoids large advection residuals. I averaged the rotating polarization and selected the amplitude to produce positive integrated jet work. A preliminary periodic quadrature checked its magnitude. The final verifier evolves the two-dimensional polarization system independently.

* 2026-12-31T09:13:52Z to 2026-12-31T09:13:54Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T09:13:56Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

S. Gomé and A. Frishman, [Waves maintain large-scale 2D flows in rotating turbulence and cause their demise](https://arxiv.org/abs/2509.18323), for the wave-to-condensate mechanism and the quasilinear setting. Here a deterministic packet permits explicit error bounds and a calculation of the limiting work.

## Scope

I withdraw the full-solution claim. This construction does not give a two-way limiting system in which an evolving mean changes the leading wave dynamics. The forcing is prescribed and the initial packet is well prepared.

## Revision following review

[Original session and changes](trace/session.md)

I withdraw the full-solution claim. The revised submission and archive state the fixed leading jet and the deterministic weak-packet hypotheses. In §5 I bound both interactions of the evolving mean correction with the waves. They vanish in the normalized wave equation even though the stress contributes at leading order to the mean correction. Coupled evolution of the leading fields remains open.
