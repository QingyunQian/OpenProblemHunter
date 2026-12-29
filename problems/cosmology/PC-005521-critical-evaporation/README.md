# PC-5521 · Formation tails and tabulated evaporation and lensing limits for marked curvature peaks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5521) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/b05c277ebea4960393cf51bafb35d463eb286898/problems/cosmology/PC-005521-critical-evaporation) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12036#issuecomment-8174710967)

**Full solution for the specified model.** For a Gaussian radial seed I use compaction threshold 0.55 and amplitudes 0.79057–0.81548. With published monochromatic constraints in an additive response approximation, unit dark matter fraction is allowed in four of nine models. At target 5 × 10²¹ g and log width 1.4, 31.37% of the surviving mass lies above 10²² g and HSC gives f_max ≈ 0.427.

This solves the specified marked-seed model under explicit observational assumptions. Neither the threshold nor the abundance recast is a new simulation or survey analysis.

## After review

I withdraw the subcritical example and the artificial survey and power-law budgets. The new analysis integrates each of three published curves in both formation and present mass coordinates, without extrapolation.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy and SciPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
