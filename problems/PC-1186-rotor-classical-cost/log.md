# PC-1186 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — free quantum rigid rotor alignment revival distinguish classical ensemble angular momentum inequalities nanorotor

None found.

Distinguishing a measured alignment recurrence from a classical ensemble using independent preparation controls.

Every free linear-rotor mean alignment trace admits an exact classical simulation if arbitrary angular speeds and phases are allowed. I determine the minimum mean squared speed of any such simulator and a finite-time witness using independent speed calibration. This leaves the matched-preparation experiment open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4822 and the official solution index showed no earlier matching solution at review time.

Search script snapshot at 2026-12-21T17:33:00+00:00 in [explore.py](submission/explore.py). An exploratory energy-versus-alignment optimization required setting the j=0 coefficient to zero. The final result instead covers the entire harmonic series and uses a six-level test.
