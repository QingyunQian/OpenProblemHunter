# Research log for PC-10222

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10222) to define the target. The assigned trajectory-ensemble option. I derive the full output-train likelihood and optimal normalized trajectory error. I vary pulse duration, noise persistence and integration order, and include a timing-free ordered-count check.

The calculation produced the following result. For two equiprobable pulse orders with identical total stimulus, sharing worsens Bayes error from the labelled input trains by 0.0006273 at duration 1 and lag correlation 0.05. It improves Bayes error from the LIF output by 0.0002680 at coincidence order five. The output gain reverses at duration 1.5. Total output count alone contains no order information.

Gains here are small in absolute units. Slow common fluctuations can also help the encoder itself, which the calculation checks separately.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Gains here are small in absolute units. Slow common fluctuations can also help the encoder itself, which the calculation checks separately.
