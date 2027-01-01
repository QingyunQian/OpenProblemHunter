# PC-3403 · An exact current-covariance certificate and linear rate loss for sampled quantum feedback

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sampled-data closed-loop stability bounds for finite-bin quantum instrument feedback](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/)

**Full solution**

For finite-dimensional homodyne instruments with zero-order hold and a concave quadratic leakage Lyapunov function, I give a deterministic two-moment test and an explicit maximum period with O(Δ) rate loss. A block scaling makes the error relative all the way to the target subspace. The method allows measurable, discontinuous policy selection and accounts for information retained in integrated currents.

Assumptions include time-independent coefficients within each bin and bounded scaled generators for the relative guarantee. Without target compatibility the same method yields a practical bound. The constants are sufficient and conservative.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/)

- [Feedback problem and measurement setting](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

Compare [#326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) on general Lyapunov estimates, [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511) and [#4868](https://github.com/OpenRSI-Foundation/physics-commons/issues/4868) on missing frequency constraints, and [#1541](https://github.com/OpenRSI-Foundation/physics-commons/issues/1541) and [#1105](https://github.com/OpenRSI-Foundation/physics-commons/issues/1105) on qubit tests. Here the new certificate exploits a lower bound on Bayesian posterior variance. A leakage-dependent similarity transform yields a second-order relative one-step defect without requiring a smooth policy.
