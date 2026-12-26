# PC-2488 · Matched open-lattice winding phases and a half-charge consistency test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2488) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Direct ground-state overlaps give a phase within 0.048 pi of Laughlin winding on a five-by-five open cluster despite a missing half-charge plateau. An edge-size comparison moves a phase by 0.956 pi, far more than the last mesh correction.

Twelve controlled open-cluster calculations with one-pin references, residuals, spectral gaps, three mesh sizes and charge diagnostics.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Results](trace/check.txt).

Partial result. No assertion of well separated anyons or convergence to statistical pi. Edge displacement also changes the available flux at fixed particle number.

## Sources

[Hofstadter quasiholes](https://arxiv.org/abs/1910.05222), [interferometry](https://doi.org/10.1103/mmhn-1c2c), [single impurity](https://arxiv.org/abs/2608.06233).
