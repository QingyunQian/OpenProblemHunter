# Research log for PC-4326

## Public research excerpts

Read the matching request and the previous inverse approach. A pure quadrupole harmonic truncation would discard part of the specified exterior, so I retained the full collar. Added a strain-dependent stored energy to specify stress for other configurations. A remote differencing check evaluated five compositions, three angles, the spherical control and both signs of deformation. The largest sampled discrepancy was below 1.9e-5 in the chosen units. Matching is proved analytically.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This is inverse material design. Composition varies along the sequence. No stability or universal bound for other matter is asserted.
