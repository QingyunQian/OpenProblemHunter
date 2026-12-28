# Research log for PC-10210

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10210) to define the target. A structural counterexample and an if-and-only-if fanout criterion for the heterogeneous-coupling class. I use the power-law rescaling test and compare direct graph propagation with an exact conditional calculation.

The calculation produced the following result. Two bidirectionally connected spiking circuits with the same degree histogram, edge weight histogram, cutoff and exact burst duration law give different answers to amplitude-rescaled collapse. The second circuit has two subsequential profiles separated by 1/2 on a macroscopic interval. A modified construction makes the relative size modulation quadratically small in the waveform perturbation.

The size distribution has a power-law envelope. Refractoriness suppresses within-burst echoes. The matched four-model empirical comparison and time-warping test are open.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The size distribution has a power-law envelope. Refractoriness suppresses within-burst echoes. The matched four-model empirical comparison and time-warping test are open.
