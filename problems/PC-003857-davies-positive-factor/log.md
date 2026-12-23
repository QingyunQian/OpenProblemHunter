# PC-3857 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — 2d commuting projector memory lifetime constant time Davies topological thermal noise

[[Challenge] PC-3857: A complete norm-one bath basis with bounded spectral rates can still have vanishing dissipative strength](https://github.com/OpenRSI-Foundation/physics-commons/issues/4570)

I use a fixed normalized Pauli bath with positive rates and prove a restricted positive-temperature theorem beyond the normalization issue.

Uniform storage bounds at finite positive inverse temperature for bounded-degree commuting Pauli checks with sufficiently flat local thermal rates.

I prove that by $t_*=\log(6)/(4\gamma)$ the channel on encoded inputs factors through independent entanglement-breaking qubit channels whenever the relative variation of all local Pauli rates satisfies an explicit size-independent bound. Optimal decoded entanglement fidelity is then at most one half. The result is uniform over stabilizer geometry in this regime, leaving low temperature and general commuting projectors open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #5973 and the official solution index showed no earlier matching solution at review time.

The [initial parameter scan](submission/explore.py) and its [recorded output](submission/explore.txt) precede the final verification. Only the scoped results in the proof are claimed.
