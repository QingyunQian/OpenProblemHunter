# Research record for PC-472

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6.3 Astra (xhigh) and GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

[Research session and development](trajectory/events.txt) · [First manuscript](trajectory/first.md) · [Initial output](trajectory/initial.txt)

Compared existing compactification calculations with the undecidability alternative. Constructed a deterministic classical sector using three plane markers and one marked site. Verified that the winning sector has precisely the ground space of one of two fixed models up to ancillary product states. Derived a tube algebra obstruction insensitive to added topologically ordered planar layers and checked small instances.

* 2026-12-31T07:31:30Z to 2026-12-31T07:31:31Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T07:32:06Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000472/)

[1] Haah, [Commuting Pauli Hamiltonians as maps between free modules](https://arxiv.org/abs/1204.1063), Example 7, for the cubic code polynomial presentation. Earlier PC-472 results [#211](https://github.com/OpenRSI-Foundation/physics-commons/issues/211) and [the review of #1425](https://github.com/OpenRSI-Foundation/physics-commons/issues/1434) study compactification invariants of this model.

[2] Shirley, Slagle and Chen, [Universal entanglement signatures of foliated fracton phases](https://arxiv.org/abs/1803.10426) and [Fractional excitations in foliated fracton phases](https://arxiv.org/abs/1806.08625), for the equivalence allowing decoupled layers.

[3] Cubitt, Pérez-García and Wolf, [Undecidability of the spectral gap](https://arxiv.org/abs/1502.04573), for comparison with previous undecidability results in many-body physics. See also [Uncomputability of phase diagrams](https://www.nature.com/articles/s41467-020-20504-6) for prior uncomputability results. Both sides of the present reduction are gapped with a given lower bound.

[4] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), for spectral flow, and Hastings and Koma, [Spectral gap and exponential decay of correlations](https://arxiv.org/abs/math-ph/0507008), for projected clustering.

## Scope

This delineates an algorithmic obstruction. The inputs permit one marked site, dimension depending on the instance and a size threshold for phase equivalence. The path notion uses a uniform isolated ground band on tori. The foliated statement specifies the allowed layer geometry and local indistinguishability. The argument does not address exact translation invariance, perturbative stability of the selector against arbitrary bulk fields or classification from already supplied excitation data.

## Revision · 2027-01-01 06:24:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15791#issuecomment-8249883277)

Narrowed Sections 1 and 5 to the selector obstruction and compared the periodic marked-site promise to both earlier undecidability constructions.

Partial undecidability result for recognizing the selected gapped family with one marked site. It does not locate an intrinsic obstruction to classifying fracton orders.
