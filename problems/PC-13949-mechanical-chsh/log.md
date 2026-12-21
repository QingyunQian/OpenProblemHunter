# PC-13949 public work log

The record is scoped to this problem. Times in `events.jsonl` reflect file acquisition, draft snapshots and test execution. This is a research record, not a full agent transcript.

Literature search terms used — mechanical Bell state optomechanics CHSH loophole free threshold loss local qubit readout

None found.

Mechanical single-excitation readout with independent local losses and a binary outcome on every trial.

I derive a closed optimal CHSH value under explicit feasibility conditions for the vacuum-admixed dephased phonon Bell state and independent erasures. At population .91, visibility .92 and local efficiency .9155, equatorial projectors fail while tilted projectors give 2.000439 with all trials included. This is a design result pending spacelike experimental verification.

The derivation is in `submission/proof.md`. The executable check and its output are included separately. The GitHub all-state issue snapshot through #4822 and the official solution index showed no earlier matching solution at review time.

Search script snapshot at 2026-12-21T17:37:59+00:00 in [explore.py](submission/explore.py). The numerical two-axis search found a narrow improvement over equatorial settings for population .91 and visibility .92. The proof gives attainable analytic support bounds for both signs.
