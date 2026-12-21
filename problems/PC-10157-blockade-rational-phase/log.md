# PC-10157 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — Rydberg blockade atom photon entangling gate individual atom photon interfaces optical cavity certification fidelity

None found.

A leakage-free entangling pulse for a symmetric driven pair, assuming individual rotations and an idle cavity during the gate.

In the finite-blockade three-level model every exactly returning global square pulse with rational conditional phase in turns has denominator dividing three. A nontrivial third is attainable at explicit parameters, and two copies interleaved with local gates give exact CZ, optimal in the class of individually returning pulses. The combined cavity experiment is still required.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4822 and the official solution index showed no earlier matching solution at review time.

Search script snapshot at 2026-12-21T17:35:06+00:00 in [explore.py](submission/explore.py). The small-gap polynomial scan with a phase distance filter above .48 returned no examples. Lowering that filter to .20 gave k=3 and gaps 4,3 with the root near -1.6666667. The submitted certificate checks the rational specialization independently.
