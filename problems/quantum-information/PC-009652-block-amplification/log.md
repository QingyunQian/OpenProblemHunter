# Work log for PC-9652

The key was to make the sum of discarded block terms small after decoding every output state. A rational resolvent avoids computing a spectral cutoff. Allocating the error budget across blocks instead of edges permits a tunable loss in the soundness factor.

Run `python3 verify.py`. Exact rational positive-semidefiniteness tests passed in twelve noncommuting four-site instances. The final adjustable cutoff follows by substituting the new positive parameter in the uniform inequalities.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
