# Research log for PC-91230

## Public research excerpts

I reviewed the original universal bound and tested moments on projected cones. An initial raw second-moment estimate used the wrong normalization and failed the exact cone integral. I separated the conditional fiber variance from the regression error, then used a synthetic body with the same midpoint and shorter fibers. The calculation checks the cone identities, a family with variable plateaus and the polynomial threshold.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The general problem is open. The estimate has little force at large curvature imbalance.
