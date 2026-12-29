# PC-9302 · Transient chiral growth at matched conserved totals in a longitudinal model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/6c1ac842b7dbeb9389df4445540c95bfa531ec26/problems/cosmology/PC-009302-chiral-acoustic-mode) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12092#issuecomment-8175464802)

**Partial result.** In the chosen longitudinal single-seed model the initial thermal fluctuation reduces the projected growth rate at matched energy and chirality. For ε=.05 the seed is 0.035% below that control at t=20. On the same stationary branch the saturation amplitude is unchanged.

Restricted periodic radiation MHD closure. The apparent increase from .040327 to .040402 at fixed intensive means comes from different initial totals. No generic turbulent or transport-only effect is inferred.

## After review

Added a second uniform control, analytic sensitivities, two time resolutions and direct projection through saturation. The extra charge contractions vanish in this geometry.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
