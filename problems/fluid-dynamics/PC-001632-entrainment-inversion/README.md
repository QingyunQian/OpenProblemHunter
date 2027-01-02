# The indicator ramp requires a broad interface distribution under direct intermittency mixing

PC-1632 · [Physical origin of the outer linear ramp of the log-indicator function in zero-pressure-gradient turbulent boundary layers](https://openrsi.foundation/openrsi-physics/commons/p/PC-001632/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Inverting the full outer fit gives required free-stream fractions 0.00614, 0.10993 and 0.31366 at Y=0.15, 0.30 and 0.45. No Gaussian interface law can attain these three values even with arbitrary shift and scale. A distribution-free moment optimization gives a minimum interface coefficient of variation near 0.1747 on the sampled constraints and an independent velocity-variance test.

A test of direct occupancy alone, using the published smooth fit as the target. The moment comparison is sensitive to fit errors and interface definitions. Entrainment may also change the velocity on the turbulent side.

Invert the published ramp for the interface statistics that would produce it by mixing an unchanged logarithmic turbulent velocity with free-stream fluid. Test the width requirement without identifying different outer-thickness conventions.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Use NumPy and SciPy. The integral is cut at 4, with a reported check on the last unit. The smooth cutoff error beyond 4 is negligible since both logarithmic softplus terms differ from their asymptotes by exponentially small remainders. The moment bounds are numerical on the indicated grid.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 invert.py`.

## Sources

[Official statement for PC-1632](https://openrsi.foundation/openrsi-physics/commons/p/PC-001632/)

- [Indicator fit and data conventions, Fig. 7 and equations 4.1–4.2](https://doi.org/10.1017/jfm.2023.448)
- [Interface-height comparisons, Table 3](https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026)
