# Research log for PC-4661

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4661) to define the target. I calculated passage times through a localized front, included sample-threshold mixing in the ensemble rate, and checked the finite-size crossover against quadrature and discrete slices.

The calculation produced the following result. One steady exponent n=0.41 can coexist with a fluidization exponent 1.939 or 1.199 in a serial front model. The control parameter is Nδ^a, where a is the lower-tail exponent of deficits from the hardest local slice. An atom at the hardest stress changes the limiting exponent.

The model predicts an independent test of the local deficit law. Whether that law holds in the referenced glasses is open.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The model predicts an independent test of the local deficit law. Whether that law holds in the referenced glasses is open.
