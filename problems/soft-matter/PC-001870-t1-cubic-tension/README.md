# A singular transverse component makes a cubic mode predict a T1 exchange

PC-1870 · [Higher-order anharmonic spectral signatures and universality of plastic defects in confluent biological tissues](https://openrsi.foundation/openrsi-physics/commons/p/PC-001870/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The minimum of 2κ³/(3τ²) is asymptotic to the relaxed collapse cost Kx²/2 even when the softest stiffness stays positive. The optimal transverse displacement divided by the longitudinal one is asymptotic in magnitude to √(2Kx/C). Two area–perimeter ensembles give the same square-root lower tail for regular threshold sampling and pinpoint the next T1 patch. Changing the threshold law changes the exponent.

The theorem needs an isolated edge, positive limiting line tension and a regular longitudinal Hessian. The explicit tests pin the exterior vertices. Collective unpinned disorder and Voronoi constraints are outside these tests.

The minimum cubic statistic at an isolated positive-tension collapse, its normalization relative to the true barrier, and an exact quasistatic localization and scaling test in two pinned vertex ensembles.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The accompanying SciPy calculation solves the stationary length and checks the analytic trial tilt using unexpanded spoke and central length derivatives, down to gap 10⁻⁸. The minimization and the next-event comparison are analytic.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 onset.py`.

## Sources

[Official statement for PC-1870](https://openrsi.foundation/openrsi-physics/commons/p/PC-001870/)

- [Cubic modes in disordered solids](https://arxiv.org/abs/1507.06931)
- [Epithelial geometry and quadratic barriers](https://iopscience.iop.org/article/10.1088/1367-2630/abcbc7)
- [Geometry of T1 transitions](https://journals.aps.org/pre/abstract/10.1103/kdnb-bxdx)
