# Research log for PC-10223

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10223) to define the target. The specified-protocol option, with reciprocal dendritic current, two leak times and first-spike discrimination. The finite packet is nonzero in width. I include a seven-input instantaneous control and 40 parameter combinations under each current normalization.

The calculation produced the following result. A passive two-compartment readout with a finite-rise, finite-decay synapse has an explicit threshold-count criterion. At fixed rise/decay times and both leak times equal to 3, changing axial conductance from 1 to 3 moves the shared/independent discrimination ratio from 1.077 to 0.849. A crossing follows by continuity. Peak- and charge-controlled synaptic changes can have opposite effects.

The receiving cell has a long absolute refractory interval. This resolves a passive model, leaving active dendrites and sustained responses outside the claim.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The receiving cell has a long absolute refractory interval. This resolves a passive model, leaving active dendrites and sustained responses outside the claim.
