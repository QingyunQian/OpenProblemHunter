# Research record for PC-257

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared stabilizer and circuit-support criteria with the clean deformed toric code. Derived a boundary quotient spectrum for arbitrary edge weights and finite groups. Used pinned-spin mixing separately for the quotient entropy and for local entropy cancellation. Constructed a heat-bath parent and an exact bounded-cluster circuit. Checked Schmidt blocks on a nonabelian graph.

* 2026-12-31T07:19:33Z to 2026-12-31T07:19:34Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:20:07Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/)

[1] [Kitaev, Fault-tolerant quantum computation by anyons](https://arxiv.org/abs/quant-ph/9707021). [Castelnovo and Chamon, A quantum topological phase transition at the microscopic level](https://arxiv.org/abs/0707.2084), on the deformed toric code and the two-dimensional Ising model. In particular persistence of topological entropy in the clean high-temperature Ising regime is prior work.

[2] [Kim et al., Universal lower bound on topological entanglement entropy](https://arxiv.org/abs/2302.00689) and [Han et al., Resolving spurious topological entanglement entropy in stabilizer codes](https://arxiv.org/abs/2604.27053).

[3] Earlier PC-257 work includes [#70](https://github.com/OpenRSI-Foundation/physics-commons/issues/70) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1751) on square-free stabilizers and support bounds for dressed doubles, [#7599](https://github.com/OpenRSI-Foundation/physics-commons/issues/7599) on prime-square CSS codes and [#10702](https://github.com/OpenRSI-Foundation/physics-commons/issues/10702) on general cyclic Pauli codes.

[4] [Bachmann et al., Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), on spectral flow. [Cha, Naaijkens and Nachtergaele, On the stability of charges in infinite quantum spin systems](https://arxiv.org/abs/1804.03203), for superselection-sector stability results including abelian doubles.

## Scope

The requested guarantee is a sufficient condition. This does not classify every gapped state. The entropy estimates use neither circuit optimization nor translation invariance. General weak filters have a uniformly gapped path to the quantum double, which need not be an exact finite-depth map. The bounded-cluster construction meets the strict finite-depth convention.
