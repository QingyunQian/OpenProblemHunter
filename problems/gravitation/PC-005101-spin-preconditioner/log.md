# Research log for PC-5101

## Public research excerpts

A default root solver stalled on the continued shape. A complex-step Jacobian required removing an inadvertent real cast. A three-vector iteration failed the tolerance within its step budget, so the final comparison oversamples equally with six vectors. Initial serial PCG calls reduced iterations but lost in elapsed time. Batching active columns changed that outcome at the largest resolution. See events.jsonl for the failures and remote outputs. All timings within each comparison use one CPU thread on the same server.

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Time-symmetric binary initial data near the common-horizon threshold. No general speedup is claimed. Shared geometry preparation is itemized separately. At L=20 and separation 1.52 dense assembly wins. Each timing is a single observation on the same shared CPU with one BLAS thread.
