# PC-635 · An all-ergodic-state spin-wave estimate and a magnetization bound uniform over phases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Translation-invariant pure phases of the low-temperature classical Heisenberg ferromagnet](https://openrsi.foundation/openrsi-physics/#commons/p/PC-635)

**Partial result**. The order and orientation part of the pure-phase question. Every translation-ergodic Gibbs state has nonzero magnetization at sufficiently low temperature. I also obtain a quantitative transverse Gaussian approximation uniform over states and averaging scales.

For unit coupling and $`G=(-\Delta)^{-1}`$, every such state satisfies $`m^2\ge1-3G(0)/\beta`$ and $`m=1-G(0)/\beta+O_d(\beta^{-2})`$. The transverse variance is between $`m^2`$ and one times the free-field variance. A normalized transverse average has Wasserstein error $`O_d(\beta^{-1/2})`$ for any nonnegative finite weights, even varying with temperature.

I do not establish uniqueness at a given orientation. Distinct phases could still have the same low-temperature limits and fluctuation estimates.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
