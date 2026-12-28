# Research log for PC-11842

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11842) to define the target. The survival question of Sec. V, for every positive absolute visibility threshold or positive large-scale contrast, with translations allowed. I give the theorem for the continuous-time spectral dynamics and explicit energy hypotheses for a continuum version.

The calculation produced the following result. For the fixed drag-free box with Gaussian white shell forcing and positive viscosity, continued survival of a resolved lattice has an exponentially decaying upper bound. Mean lifetime is finite even at zero mean energy drift. No invariant probability can be supported entirely on intact lattices.

This concerns uninterrupted survival. It permits stationary statistics with recurrent formation. A zero-contrast topological convention is outside the theorem. The bound may be extremely weak numerically.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This concerns uninterrupted survival. It permits stationary statistics with recurrent formation. A zero-contrast topological convention is outside the theorem. The bound may be extremely weak numerically.
