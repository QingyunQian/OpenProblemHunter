# PC-1441 · How large a constriction core would let a 20 percent fault-energy drop explain hydrogen suppression?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is stacking-fault energy reduction sufficient to suppress cross-slip in austenitic steel?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

**Partial result**

At 300 K and zero applied stress a calibrated line model with a core one tenth of the original ribbon width predicts rate ratios 1.03×10⁻¹¹ to 4.58×10⁻¹⁰. Matching the reported hydrogen barrier of 3.5 eV by this mechanism alone would require a core at least 44.89% as wide as the original ribbon. I prove monotonicity and give thresholds for both hydrogen contents.

This compares activation barriers on the same scale under a fixed-prefactor, fixed-elasticity hypothesis. The atomistic reference is used for calibration and comparison, not as a measurement of a zero-stress 300 K rate. Core structure, solute binding and post-constriction success remain independent uncertainties.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](ribbon.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

- [Hydrogen and cross-slip review](https://link.springer.com/article/10.1007/s10853-017-1978-5)
- [Molecular dynamics barriers for the specified alloy](https://doi.org/10.1016/j.commatsci.2025.113990)
- [Short-range order as another localization mechanism](https://doi.org/10.1016/j.ijsolstr.2025.113662)
