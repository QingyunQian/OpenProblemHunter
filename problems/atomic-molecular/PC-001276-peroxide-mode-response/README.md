# PC-1276 · Equilibrium response of the parity-violating energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Solution and numerical table](submission/solution.md) · [Reproduction notes](log.md) · [Selected research record](trace/session.md)

The target is the first and second weak derivative along each of six specified mass-weighted modes of gauche peroxide. The predictor uses a common adjoint, a tangent for each mode, and fixed-density Fock matrices. The independent test uses 25 converged four-component calculations. The [comparison](comparisons.txt) includes raw finite differences and the signed Cartesian paths.

The two reused modules are identified in the paper. The fitted energy surrogate from the related problem is unused.
