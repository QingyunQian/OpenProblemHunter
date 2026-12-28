# Research log for PC-14861

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14861) to define the target. Part (i), random sequential Metropolis with an exogenous edge list and immediate insertion at first feasibility. This concerns equilibrium with the last edge marked, assuming high-probability success.

The calculation produced the following result. For every k ≥ 4 and every positive single-minority weight, one of two local tests at the last inserted edge detects a nonzero equilibrium error. The isolated-edge matching weight 1+1/k fails strictly on two edges even in the large-system limit.

An unmarked bulk bias, divergence of the algorithmic time and the threshold identification in (ii) remain open.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

An unmarked bulk bias, divergence of the algorithmic time and the threshold identification in (ii) remain open.
