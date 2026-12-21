# PC-9613 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — Marshall mirror revival robust pulse radiation pressure frequency error shaping positive force oscillator control

None found.

Suppressing detuning-induced loss of a single-photon revival without sacrificing the intermediate mirror displacement.

For nonnegative bounded radiation pressure closing in one nominal period, the optimal first-order residual amplitude at half the maximum midpoint position shift is $2(\pi-\pi/\sqrt3)$ in scaled units. A three-switch half-period profile attains it and a short extension construction removes the linear error. Hardware and the nonclassicality test remain open.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4806 and the official solution index showed no earlier matching solution at review time.

The initial grid LP (see submission/run9613 and exp9613.py) located switches near pi/6, pi/2 and 5pi/6. Its comparison caught an integration constant error in the first draft. Re-evaluating the primitive at all four endpoints gives the corrected expression in the proof.
