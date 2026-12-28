# Research log for PC-4158

## Remote verification log

2026-12-28 10:41–10:42 UTC. Read the target ensemble and planar random-walk density formulas. Closing a polygon with just two final edges leads to a rare successful closure and nonconstant Jacobian. Rotating three long blocks keeps the Jacobian on the natural order-N scale, with small determinants removed at controlled probability cost.

2026-12-28 10:42:49–10:44:07 UTC. Single-thread remote CPU, standard-library python3 verify.py with seeded proposals at epsilon = 0.10.

~~~
N 306 draws 300 proposals 29279 seconds 52.637
max transverse S 7.943793868394391e-30 max tested longitudinal S 1.4261954267531132e-26
block statistic 0.6810955956217416 ideal untruncated mean 0.6688524590163935
N 100026 draws 1 proposals 38 seconds 25.005
max transverse S 5.98989352034005e-28 max tested longitudinal S 1.0863897607192627e-24
block statistic 2.045708176942166 ideal untruncated mean 0.6666733316670832
~~~

The small run checks every longitudinal mode of the last draw and every draw's single transverse constraint. The large run checks five longitudinal modes and the transverse constraint. The large sample is a runtime and residual check only. Its one-block statistic is not an estimate of the mean. The 300-draw mean is a diagnostic against the exact untruncated bridge identity. The weighting guarantee comes from the analytic density calculation.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The controlled law is for the specified long-channel family. Bounded aspect ratios remain open. The TV guarantee concerns the ideal continuous algorithm, with a floating-point implementation supplied for checks.
