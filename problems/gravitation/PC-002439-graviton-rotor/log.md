# Research log for PC-2439

## Public research excerpts

Read PC-2439, the H₂ rotational line table, the mass-quadrupole normalization and static anisotropy data. A search for molecular graviton line emission also returned ordinary electromagnetic minihalo line studies. Replacing nuclear mass by charge misses the electronic quadrupole, so I used the tabulated E2 coefficient. Included the magnetic-gradient estimate to separate ortho leakage from a para cascade. Remote Python integrated the pair phase space and checked the moment-of-inertia cancellation and the population sensitivity. The maximum-population luminosity was 1.736e-9 W. The result is robust to dropping both weak competing channels.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

A negative observability result for the specified transition and source. The sensitivity ceiling uses only the E2 rate and is insensitive to uncertainty in the suppressed channels.
