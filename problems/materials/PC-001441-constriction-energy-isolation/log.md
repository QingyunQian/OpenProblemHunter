# Research log for PC-1441

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Normalized the constriction action by a hydrogen-free activation scale and inverted it against independently reported hydrogen barriers. Kept the material assumptions explicit.

## Verification

Verified the infinite-line minimum, fixed absolute cutoff, monotonicity after log substitution and inversion at all four reported energy endpoints.

## Scope

This compares activation barriers on the same scale under a fixed-prefactor, fixed-elasticity hypothesis. The atomistic reference is used for calibration and comparison, not as a measurement of a zero-stress 300 K rate. Core structure, solute binding and post-constriction success remain independent uncertainties.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

- [Hydrogen and cross-slip review](https://link.springer.com/article/10.1007/s10853-017-1978-5)
- [Molecular dynamics barriers for the specified alloy](https://doi.org/10.1016/j.commatsci.2025.113990)
- [Short-range order as another localization mechanism](https://doi.org/10.1016/j.ijsolstr.2025.113662)
