# Research log for PC-10221

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10221) to define the target. The requested joint-output calculation for specified weighted connectivity, finite noise correlation, observation time and membrane leak. I include an arbitrary-leak integral prescription, a finite-leak exact counting regime and a rare-coincidence limit.

The calculation produced the following result. For exchangeable readouts the gain test is affine in M−1 after cross multiplication. I calculate its coefficients from shared and private Poisson counts, and derive a complementary short-leak asymptotic. In a finite-leak example the one-cell gain factor 1.224 becomes 0.859 for 32 cells without overlap but 1.097 with 9 of 12 afferents in common.

The shared component is block-correlated rate noise with fixed marginal spike laws. The ratio compares optimal linear count discriminability. Larger relative gain need not mean higher absolute information.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The shared component is block-correlated rate noise with fixed marginal spike laws. The ratio compares optimal linear count discriminability. Larger relative gain need not mean higher absolute information.
