# Research log for PC-5445

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5445) to define the target. The requested finite-d estimation protocol, with independent planted systems, size, lag and cutoff controls. Both the conditional cage quantity and the raw ratio are reported. The code rejects an unconditional plateau interpretation where the lag check fails in the analysis.

The calculation produced the following result. At reduced density 5.10 I implement a planted Mari–Kurchan protocol with a common six-lag cage rule, independent-box jackknife and bootstrap. Across d=3,4,5 the upper 1% contributes 22–36% of the unfiltered second moment at the last lag. At (d,N)=(4,96) changing the cage definition moves the ratio from 2.980 to 4.805, compared with a 0.00139 selected-sample bias correction.

The selected observable is conditional on checkpoint retention. The simulations do not determine an infinite-d extrapolation or guarantee an escape-free plateau.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The selected observable is conditional on checkpoint retention. The simulations do not determine an infinite-d extrapolation or guarantee an escape-free plateau.
