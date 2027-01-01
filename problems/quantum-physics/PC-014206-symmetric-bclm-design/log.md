# Research log for PC-14206

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Symmetrization turns equal reference overlaps into a one-parameter Gram problem. Pair exclusion can then be optimized analytically over the even and odd measurement blocks. A separate statistical rule avoids assuming identical actual overlaps in the laboratory. Every lost trial is counted conservatively.

## Verification

The direct sum over permutations leaves the reference common and the output Gram off-diagonal real. The even-block bound follows from T² ≤ T, and the rank-one construction saturates it. I checked the simplex amplitudes and the two one-sided confidence tests including the upward calibration bias. The final comparison is close, since 2(1 + 630/640) = 3.96875 and 21 times 0.189 equals 3.969. These are design thresholds, not data.

## Scope

The protocol requires controlled reproducible pure preparations and an independent calibration of their reference overlaps. The shot counts and pass thresholds are design specifications. No data or experimental certification are claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014206/)

[1] G. C. Knee, [Towards optimal experimental tests on the reality of the quantum state](https://arxiv.org/pdf/1609.01558), for the BCLM ratio, noise accounting and earlier finite-design optimization.

## Prior work on this problem

Knee optimized finite designs numerically, including error budgets. No earlier solution was located for this problem.
