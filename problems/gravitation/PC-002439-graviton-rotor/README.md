# PC-2439 · Vibrationally averaged graviton emission and photon-counting limits for H₂ S(0)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2439) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/0684af3aba66a44c5865497a6d01b1f1ad6a39c7/problems/gravitation/PC-002439-graviton-rotor) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11937#issuecomment-8173081780)

**Full solution for the specified model.** The BO radial transition integral for H₂ S(0) raises the graviton rate by 11.29% to about 4.62 × 10⁻⁴⁶ s⁻¹. At fixed pump the line deficit stays below 1.58 × 10⁻³⁵ in this model. At the reference collisional rate the cloud emits about 4.45 × 10⁻¹¹ W in gravitons.

I compute this chosen transition and cloud, including the competing loss estimates and a photon shot-noise test. The resulting negative detectability conclusion is specific to this test.

## After review

Replaced the frequency-calibrated inertia in the graviton amplitude by the radial J=0 to J=2 matrix element and recomputed all powers, loss fractions and the ideal photon requirement. The old numerical ceiling is withdrawn.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy and SciPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
