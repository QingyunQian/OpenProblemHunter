# Research record for PC-91528

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

The initial calculation addressed limits of path teleportation. The main proof instead uses a purification of an alternating subspace, with a finite signed-permutation measurement to prepare the projected term. The calculation of the reduced purity was simplified to an average over fourth roots of unity. No design-existence theorem is needed. The last run uses full tensor coordinates at small dimensions to check the equations and verifies the choice of exponents separately.

* 2026-12-31T04:43:29Z to 2026-12-31T04:43:30Z UTC · [outline](trajectory/outline.txt)
* 2026-12-31T04:54:58Z to 2026-12-31T04:54:58Z UTC · [exterior](trajectory/exterior.txt)
* 2026-12-31T04:55:56Z to 2026-12-31T04:55:57Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T04:58:17Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091528/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15292)

[1] Multi-DAC, [Exact Cut-Cone Phase Transition, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-unbounded-gap/documentation/main.tex). Three-wire teleportation, the SWAP decomposition and the earlier square obstruction below $1/3$.

[2] Multi-DAC, [Biased Coherent-Erasure Quasinorms, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-breakdown-and-gap/documentation/main.tex). Coherent addition and the obstruction under domination by a Bugár–Vrana upper functional.

[3] Multi-DAC, [Subsystem Spectral Pullbacks, §3](https://github.com/Multi-DAC/releases/blob/f287fadb9b86955d7d551bb9c7a7f3a0fd27be0c/quant-ph/alpha-locc-pullbacks-and-hypercube/documentation/main.tex). Scope of the Schatten bound for decompositions using paths. These three reports are preprints.

[Open Quantum Problems discussion of E38](https://github.com/jpbruneton/open_quantum_problems/issues/168).

## Scope

The proof uses the required value on a multipartite vector with every marginal flat. It requires no upper-functional domination. The weaker question prescribing values only on maximally entangled pairs is left open.
