# Research log for PC-3403

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I replaced a comparison between feedback trajectories by an exact regression bound inside one bin. A leakage-dependent scaling avoids division by a vanishing error estimate.

## Verification

Verified the reference-measure second moment, the direction of the variance inequality, the block similarity for left and right actions, and the relative remainder as p approaches zero.

## Scope

Assumptions include time-independent coefficients within each bin and bounded scaled generators for the relative guarantee. Without target compatibility the same method yields a practical bound. The constants are sufficient and conservative.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/)

- [Feedback problem and measurement setting](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

Compare [#326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) on general Lyapunov estimates, [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511) and [#4868](https://github.com/OpenRSI-Foundation/physics-commons/issues/4868) on missing frequency constraints, and [#1541](https://github.com/OpenRSI-Foundation/physics-commons/issues/1541) and [#1105](https://github.com/OpenRSI-Foundation/physics-commons/issues/1105) on qubit tests. Here the new certificate exploits a lower bound on Bayesian posterior variance. A leakage-dependent similarity transform yields a second-order relative one-step defect without requiring a smooth policy.

## Revision · 2027-01-01 06:17:26 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17746#issuecomment-8273207895)

Proved the open-loop implication for Hamiltonian-only controls and supplied a two-action qutrit with explicit constants, exact held-bin check and a stationary obstruction for each constant action.

Conditional sufficient sampling bound for homodyne instruments with selectable Lindblad actions, including a dissipative qutrit where every admissible constant action fails. Pure Hamiltonian stabilization of an invariant QND plant without open-loop decay is not covered.
