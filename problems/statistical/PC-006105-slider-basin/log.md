# Research log for PC-6105

## Public research excerpts

Read the quench requirement and reviewed the distinction between conditioning on zeros and sampling the entire zero manifold. The initial integer-rank program examined the sheared witness. I checked the full sector decomposition, derived a uniform small-sector deficit for arbitrary row shifts and supplied a separate gradient basin proof at the endpoint. The remote test checked five sizes up to 65,536 particles, with no numerical rank tolerance.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

This does not establish a probability uniform in size or the proposed thermodynamic discontinuity.
