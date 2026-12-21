# PC-10158 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — cavity multiqubit gate echo refocusing unequal coupling optimal sign Ising decoupling cost spectator

None found.

Equalizing all pair phases inside one composite collective gate while removing spectator couplings.

For one weak site and $m$ equal strong sites I give the minimum total positive Ising action over all local sign schedules, including a discrete magnetization correction and a constructive schedule. Arbitrarily many spectators add no action in the fast-pulse limit. Cavity realization and verification remain open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4806 and the official solution index showed no earlier matching solution at review time.

Rechecking the adjacent-grid inequality for three strong sites corrected the draft example to 4/3. The direct feasibility LP reproduces that value.
