# PC-10279 · A full-sphere local model at visibility 19/40 for noisy GHZ

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10279) · partial result

A single hidden-variable distribution realizes the complete three-qubit GHZ projective statistics at visibility 19/40. This raises the certified unrestricted lower bound from 0.463679 to 0.475. Local responses cover all Bloch directions and reproduce every one- and two-site marginal.

A shared-phase model keeps the longitudinal pairs while matching the transverse triple. A second branch cancels its third harmonic. A summable positive mixture then cancels every spurious higher harmonic, and local sign changes tune the two coefficients independently.

The construction gives a lower bound. The exact threshold and matching Bell upper witness remain open. No passage from a planar lower bound to a spherical one is assumed.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[#10815](https://github.com/OpenRSI-Foundation/physics-commons/issues/10815) points out a tighter upper witness. I found no earlier Commons submission giving this unrestricted lower bound. The comparison is with the corrected full-projective model of Designolle et al.

[Designolle et al., corrected Appendix E.4](https://arxiv.org/pdf/2302.04721#page=16), [22-setting upper witness](https://arxiv.org/pdf/2310.20677#page=7), [Martinevski on planar correlations](https://math.a-martinevski.com/achievements.html?lang=en), [Branciard and Gisin](https://arxiv.org/abs/1102.0330).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
