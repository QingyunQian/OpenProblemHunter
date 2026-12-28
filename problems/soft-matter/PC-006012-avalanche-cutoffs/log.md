# Research log for PC-6012

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6012) to define the target. Athermal quasistatic strain control in two dimensions with fixed long-wavelength coupling, six sizes, and six independent runs per cell. I measure slope drift and contrasts by deleting runs, not individual avalanches.

The calculation produced the following result. In a matched 2×2 study of reset fractions and elastic symbols, the full-release kernel contrast in the effective exponent goes from −0.0594 ± 0.0118 on L=8–48 to −0.0104 ± 0.0351 on L=24–48. Using signed stress release instead of absolute slip hardly changes the last fits. Reset fractions still have a large amplitude effect.

The small-window contrasts are compatible with a common exponent. Neither equality of the limiting exponents nor the full cross-model extrapolation is established.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The small-window contrasts are compatible with a common exponent. Neither equality of the limiting exponents nor the full cross-model extrapolation is established.
