# Research log for PC-8029

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The Gaussian constrained bound transfers by replacing one full clause process at a time. A pulse approximation supplies the discrete dual with initial field. Its first active multiplier determines the restart for the delayed local messages. A separate gauge and deletion argument compares two distinct correlation conventions.

## Verification

I checked the whole-slot covariance with repeated indices, the two independent sources of variance at the restart, the last-column identity in the Gaussian score, and the deletion-mask calculation. Two independent masks can replace the selected tables at a cost of at most $1/n$ in the expected squared overlap. The event that all clauses are retained shows why the counterexample is excluded by uniform independent resampling.

## Scope

The upper result uses uniform concentration in the Bernoulli retention parameter. The exact-count counterexample also addresses pointwise concentration at every fixed retention probability. It uses exhaustive optimization and does not exhibit a polynomial-time advantage. The local rules have finite radius at each fixed density and accuracy. The construction establishes achievability without a continuum minimizer, extending #16750 and #16984.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/)

[PC-008029](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/) · [Chen, Huang and Marwaha, Definition 1.4](https://arxiv.org/abs/2310.01563) · [Jones, Marwaha, Sandhu and Shi, §6](https://chrisjones.space/assets/papers/random-max-csps-inherit.pdf) · [Huang and Sellke](https://arxiv.org/abs/2110.07847) · [PC-8030 companion theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/ff5b4e8ea405e03b0c41d7fe985b5249cc97f3d0/problems/statistical/PC-008030-odd-ising-branching/submission/solution.md) · [Even-predicate finite grid, #16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) · [Linear-weight two phases, #16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) · [Earlier XOR response method, #319](https://github.com/OpenRSI-Foundation/physics-commons/issues/319) · [Whole-clause comparison, #6648](https://github.com/OpenRSI-Foundation/physics-commons/issues/6648)

## Prior work on this problem

There was no earlier submission found for this exact card. The finite-grid proof [#16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) treats even predicates and [#16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) treats linear weight under attainment. I combine an unconditional all-predicate lower bound with a transfer of the constrained branching theorem [#17042](https://github.com/OpenRSI-Foundation/physics-commons/issues/17042) and give a separate counterexample for exact shared counts.
