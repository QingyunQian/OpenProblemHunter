# Research record for PC-91252

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Read the proposal, the perturbative stability result and the no-cone proof. Identified an isomorphism controlling the symmetric component after multiplication by the centered primitive of squared travel speed. Established compactness of the remaining terms for arbitrary contrast, continued the operator along normalized inverse travel segments and obtained a finite-moment separation result for compact classes.

* 2026-12-31T06:45:07Z to 2026-12-31T06:45:09Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:45:54Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091252/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11214)

[Zhang and Cui, §§3 and 5](https://github.com/DelicateNorman/two-degree-buoyancy/blob/bf1f25a28c046aea74766889bc2db89cd24f947b/proof.md) for travel coordinates and the folded kernel. [#12142](https://github.com/DavetheSlayer/physics-commons-solutions/blob/4f24db03ceff01f0088ab8d12cc72df568f4ed52/pc-91252/proof.md) for the perturbative stability approach. [Ma, #12561](https://github.com/yuema137/physics-commons-tasks/blob/8044f431c4098e783ba03e261f600b7adc70d0e5/results/pc-091252-two-spectra/PC-91252.txt) for local uniqueness near constant profiles without a cone condition on the difference. I use the exact interpolation, expansion and folded first variation from this work. The analytic continuation step uses the [analytic Fredholm theorem](https://leautaud.perso.math.cnrs.fr/files/spectral-theory-2025.pdf#page=57), Theorem 5.3.1.

## Scope

This is a partial answer. Local injectivity on a generic set does not preclude distant profiles with identical data or settle the exceptional points. The finite-moment statement describes possible ambiguity and uses extra data only for that separate corollary.
