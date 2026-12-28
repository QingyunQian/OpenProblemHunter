# Research log for PC-9302

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) to define the target. I derived the temperature product terms in both currents and in the chemical equations and integrated a specified spectrum with radiation energy and momentum feedback. The test compares two Fourier grids with an independent endpoint calculation.

The calculation produced the following result. At matched mean comoving temperature and mean dimensionless axial asymmetry, a 5% cosine temperature perturbation lowers the initial projected growth from 0.020000 to 0.019950 and raises the saturated rms field from 0.040327 to 0.040402. Two conserved integrals predict the saturation independently.

The prediction is for the specified longitudinal acoustic sector in the MHD approximation. Matching integrated chirality and energy instead gives identical amplitudes on the same final branch. No universality across thermal spectra is claimed.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The prediction is for the specified longitudinal acoustic sector in the MHD approximation. Matching integrated chirality and energy instead gives identical amplitudes on the same final branch. No universality across thermal spectra is claimed.
