# PC-1360 · A two-dimensional canonical energy crossing uniform down to exact magnetization balance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical origin of the zero-magnetization constraint in ferromagnetic Ising and Potts Mpemba crossings](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/)

**Partial result**

I prove an order-one energy reversal in a two-dimensional Ising ferromagnet for every initial symmetric magnetization window, including no restriction and exact balance, for all sufficiently large even sizes. An explicit defect polynomial and kinetic clock control the reversal, and the same Gibbs preparations with ungated clocks do not reverse over the test interval.

This mechanism uses local rate variation on a decorated lattice. It does not explain the particular simple-cubic or square-lattice coarsening simulations with uniform attempt rates, or predict their late-time crossings.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/)

- [Mpemba background](https://arxiv.org/abs/2502.01758)
- [Ordering dynamics](https://arxiv.org/abs/2605.13564)

## Prior work on this problem

[#7974](https://github.com/OpenRSI-Foundation/physics-commons/issues/7974) obtains a window correction for nearest-neighbor Ising tori, conditional on a canonical gap or crossing. Here the sign reversal itself is proved in a different zero-field Ising dynamics with fixed positive rates.
