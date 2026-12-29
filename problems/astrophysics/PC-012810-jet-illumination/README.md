# PC-12810 · Conditional broad-line response of a beamed jet with finite cloud capacity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12810) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/27b586ab08f1e00a8c7939781ebc4e1abaf34ea7/problems/astrophysics/PC-012810-jet-illumination) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11988#issuecomment-8174147090)

**Partial result.** At Z/R=.8 with 5% polar weight and Q=100 the model fraction falls from 29.60% to 7.76% to 2.73% as the cap width changes from .02 to .10 to .30. At width .02 it is 4.04% with Q=10 or, with Q=100, 0.44% to 2.16% for capacities 1 to 10.

The geometry, spectral ratio and capacities are assumptions. This is a conditional hydrogen-line model without a fit to a particular outburst.

## After review

I credited the existing inverse Lorentz-factor-squared scaling and added capacity, angular and illumination tests, together with an explicit steady-state degeneracy.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 standard library and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
