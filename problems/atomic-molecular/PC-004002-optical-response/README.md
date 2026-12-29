# PC-4002 · One-electron frozen model-potential demonstration of two-component radial matching for HCl

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4002) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/d3a2aa47463bbbcb646dbee7b206af0a5c813978/problems/atomic-molecular/PC-004002-optical-response) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11990#issuecomment-8174148130)

**Partial result.** This one-electron frozen model potential gives 49.7 meV for the molecular-field splitting versus 80–85 meV. The centroid is insensitive to removing hydrogen and is sensitive to the atomic screening scale. It cannot validate the molecular formulation.

Internal matching and flux identities are consistency checks. The added independent continuum benchmark concerns a free channel. Residual-ion channel coupling, exchange and asymptotic molecular matching remain open.

## After review

Withdrew the molecular validation claim and added an absolute half-line spectral-density check across three meshes.

[Proof](proof.md) · [Checks](checks.md) · [Record](log.md) · [Sources](sources.md)

Run with Python 3 with NumPy and a single thread for each numerical library.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
