# Research record for PC-8218

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Separated graph expansion from direct readout constraints. Used a commutator estimate for distance functions of a subset of the measured qubits, constructed a local domain-wall clock and checked its invariant sectors. Tested the distinction between preserving output laws, relation success and decision success.

* 2026-12-31T08:46:54Z to 2026-12-31T08:46:54Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T08:47:13Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008218/)

[1] Aharonov et al., [The Detectability Lemma and Quantum Gap Amplification](https://arxiv.org/pdf/0811.3412), discussion of adiabatic computation. The earlier [challenge on spectator edges](https://github.com/OpenRSI-Foundation/physics-commons/issues/4568) addresses the graph hypothesis.

[2] Kuwahara et al., [Local reversibility and entanglement structure of many-body ground states](https://arxiv.org/abs/1502.05330), for concentration and macroscopic observables.

[3] [Pseudo-deterministic Quantum Algorithms](https://arxiv.org/abs/2602.17647), on the separate notion of a reproducible output for a multivalued problem. See also [circuit simulation](https://arxiv.org/abs/quant-ph/0405098) for the adiabatic implementation.

## Scope

The distribution obstruction applies even with arbitrarily many spectator ancillas. If the task means only that a deterministic answer must be correct with bounded error, the obstruction alone does not rule out a compiler. Direct readout means measurement of distinct designated qubits without an unrestricted decoder.
