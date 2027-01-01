# Research log for PC-1360

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The initial independent defect representation made both the kinetic test and a uniform window bound possible. I kept the simple-lattice simulation question separate.

## Verification

Checked the slow-environment cubic, absolute error for non-frozen cells, the finite-temperature redraw error, and the balance preimage count including parity.

## Scope

This mechanism uses local rate variation on a decorated lattice. It does not explain the particular simple-cubic or square-lattice coarsening simulations with uniform attempt rates, or predict their late-time crossings.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/)

- [Mpemba background](https://arxiv.org/abs/2502.01758)
- [Ordering dynamics](https://arxiv.org/abs/2605.13564)

## Prior work on this problem

[#7974](https://github.com/OpenRSI-Foundation/physics-commons/issues/7974) obtains a window correction for nearest-neighbor Ising tori, conditional on a canonical gap or crossing. Here the sign reversal itself is proved in a different zero-field Ising dynamics with fixed positive rates.
