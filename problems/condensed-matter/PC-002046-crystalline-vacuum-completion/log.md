# Research record for PC-2046

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared the fixed-point exception with the relative generalized-homology criterion. Formulated a microscopic symmetry test on the cut sample using product defects. Established a local correction that annihilates the chosen vector, a relative gap estimate, and an interior decay estimate using local resets. Checked the finite projection identities and a fixed-point example.

* 2026-12-31T06:23:12Z to 2026-12-31T06:23:13Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T06:24:04Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002046/)

[1] Thorngren and Else, [Gauging Spatial Symmetries and the Classification of Topological Crystalline Phases](https://arxiv.org/abs/1612.00846), §IX, on the boundary question and the fixed-point obstruction to an overly simple criterion.

[2] Shiozaki, Xiong and Gomi, [Generalized homology and Atiyah-Hirzebruch spectral sequence in crystalline symmetry protected topological phenomena](https://arxiv.org/abs/1810.00801), §3.1.1. Their connecting homomorphism already gives the criterion within generalized homology. See also [Crystalline Equivalence Principle for Anomalies](https://arxiv.org/abs/2611.15857).

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), especially §5. This supplies the locality and restriction estimates for ordinary smooth gapped spectral flows.

## Scope

This is a phase-level criterion for short-range entanglement defined by uniform local preparation without the protecting symmetry. It allows rapidly decaying interactions and gives finite-range parents for exact bounded-depth data with exact collar agreement. It is a variational criterion, not a promise of a terminating algorithm on arbitrary microscopic inputs or a theorem that all invertible phases obey a given generalized-homology classification.
