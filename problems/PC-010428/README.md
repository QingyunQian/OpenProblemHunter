# PC-10428 · A packet sensitivity and interference test on a coupled two-channel baker map

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10428) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A local operator front, marginal mixing and a matched dephasing control separate spreading, regular localization and coherent fractal confinement in a two-state kicked system. The regular and interference cases can have identical survival and spatial extent at all times.

Provides an analytic benchmark with direct unitary checks and a nuclear coherence contrast of one half. Treats regular expansion and escape separately and states measurement access costs.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Captured checks](trace/check.txt).

Partial validation on a map and regular controls. No claim of a universal classifier or of molecular potential-surface validation. General echo measurements need extra dynamical access.

## Sources

[Molecular quantum chaos](https://pmc.ncbi.nlm.nih.gov/articles/PMC9857761/), [Walsh baker eigenstates](https://arxiv.org/abs/math-ph/0512052), [nonadiabatic energy flow](https://doi.org/10.1073/pnas.2221690120).
