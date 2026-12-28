# Research log for PC-14975

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14975) to define the target. This answers the structural separation question under the given basin definition, and gives a filling law with explicit dynamical hypotheses. The examples are smooth three-dimensional flows with bounded absorbing sets.

The calculation produced the following result. A hidden attractor and a self-excited one can agree on an entire neighbourhood of the same suspended chaotic set. This preserves every embedded orbit, period, multiplier and matched section. In a mixing hyperbolic return class I derive exponential primitive-orbit growth, maximal-entropy filling and exponentially thin past cylinders.

The growth and layer estimates use hyperbolicity and mixing. No common numerical exponent is assumed for general flows and pointwise negative divergence is not imposed.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The growth and layer estimates use hyperbolicity and mixing. No common numerical exponent is assumed for general flows and pointwise negative divergence is not imposed.
