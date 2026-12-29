# PC-8641 · Conditional reconnection bias under two loop-chopping laws

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8641) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/20f40be27ab858351c34b090a3dff583ae510578/problems/cosmology/PC-008641-loop-spectrum) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12054#issuecomment-8175257111)

**Partial result.** Under c = 0.23 p^(1/3) the five-frequency F-only inverse-probability bias falls from 15.15 to 7.50 across the specified range. With the square-root law it falls from 1.58 to 1.53. At p = .007 the default three-species best rescaling error changes from 2.57 to 1.82 at 24 harmonics.

The factor above 2.47 with the harmonic remainder applies only at the stated default heavy-species inputs and cube-root law. A change of sign of the bias is parameter dependent.

## After review

Both laws were applied across all species. The sensitivity grid separately changes tensions, self probabilities, encounter strengths and the encounter matrix. The parameters are illustrative.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy 2 and SciPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B sensitivity.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
