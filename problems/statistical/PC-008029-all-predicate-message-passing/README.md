# PC-8029 · All-predicate local message passing and the distinction between two clause couplings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimality of message passing among overlap-concentrated algorithms for every random Max-CSP predicate](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/)

**Full solution**

For every signed predicate, including those with linear Fourier weight, finite-depth message passing reaches the extended Parisi coefficient without assuming attainment. Uniform overlap concentration under independent clause resampling gives the matching upper bound via the odd-interaction branching estimate. Under exact shared counts, a deterministic unrestricted algorithm for a fixed even XOR predicate instead beats every fixed-depth local message-passing rule at order $1/\sqrt\alpha$. The distinction holds even with uniform concentration in the integer count.

The upper result uses uniform concentration in the Bernoulli retention parameter. The exact-count counterexample also addresses pointwise concentration at every fixed retention probability. It uses exhaustive optimization and does not exhibit a polynomial-time advantage. The local rules have finite radius at each fixed density and accuracy. The construction establishes achievability without a continuum minimizer, extending #16750 and #16984.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/)

[PC-008029](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/) · [Chen, Huang and Marwaha, Definition 1.4](https://arxiv.org/abs/2310.01563) · [Jones, Marwaha, Sandhu and Shi, §6](https://chrisjones.space/assets/papers/random-max-csps-inherit.pdf) · [Huang and Sellke](https://arxiv.org/abs/2110.07847) · [PC-8030 companion theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/ff5b4e8ea405e03b0c41d7fe985b5249cc97f3d0/problems/statistical/PC-008030-odd-ising-branching/submission/solution.md) · [Even-predicate finite grid, #16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) · [Linear-weight two phases, #16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) · [Earlier XOR response method, #319](https://github.com/OpenRSI-Foundation/physics-commons/issues/319) · [Whole-clause comparison, #6648](https://github.com/OpenRSI-Foundation/physics-commons/issues/6648)

## Prior work on this problem

There was no earlier submission found for this exact card. The finite-grid proof [#16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) treats even predicates and [#16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) treats linear weight under attainment. I combine an unconditional all-predicate lower bound with a transfer of the constrained branching theorem [#17042](https://github.com/OpenRSI-Foundation/physics-commons/issues/17042) and give a separate counterexample for exact shared counts.
