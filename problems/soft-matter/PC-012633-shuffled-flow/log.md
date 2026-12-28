# Research log for PC-12633

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12633) to define the target. Both questions for a specified matched EPM pair in overlapping flow. The noise correlations differ. Unconditional measured-noise replay fails as an explanation across both temperatures, even retaining temporal order. I include a time-permutation control, two sizes and a smaller time step.

The calculation produced the following result. I measured every site's incoming non-self increments and drove fresh single-site models with the complete tapes. At L=16 and T=0.025 the shuffled-minus-spatial fitted exponent gap was 0.09369, versus 0.01159 in replay. The discrepancy was −0.08210 ± 0.02415 (one jackknife SE). At zero temperature the exponent discrepancy is less conclusive.

This is an empirical answer for fitted slopes, with a periodic Fourier kernel and exponentially relaxing finite episodes. It does not assert universal asymptotic exponents or exclude conditional feedback closures.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This is an empirical answer for fitted slopes, with a periodic Fourier kernel and exponentially relaxing finite episodes. It does not assert universal asymptotic exponents or exclude conditional feedback closures.
