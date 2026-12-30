# PC-4209 · A finite-time shell coefficient for shear-to-pseudo conversion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004209/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13729#issuecomment-8206189817) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/plasma/PC-004209-shear-polarization)

**Partial result.** A parallel-pressure-gradient budget bounds pseudo-polarization generation in every populated shell of an initially shear flow. At fixed Galerkin resolution and interaction strength the leading leakage is quadratic in packet aspect ratio with a coefficient given by two forced scalar equations. In 3D packet ensembles the oblique shear fraction rises from 0.9721 to 0.9988 as aspect ratio falls from 1 to 1/8, while the measured shear-projected correlation responds separately to imbalance.

Partial result at fixed Galerkin cutoff. The pressure estimate requires the unknown solution. A power law across inertial scales would require additional scale-uniform coefficient and shell-energy estimates. The packet runs span one interaction time.

[Maron and Goldreich](https://arxiv.org/pdf/astro-ph/0012491), §6.2.2 and Fig. 13, already gave the order $(k_z/k_\perp)^2$ converted fraction and a run starting with shear waves alone. I withdraw any priority claim for those observations. Here two forced passive equations determine the shell coefficient from the limiting perpendicular evolution at fixed cutoff and time.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy for the packet checks in [check.txt](check.txt). The two cosine prefactor and the zero control are analytical short-time results.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004209/)

[Oughton and Matthaeus](https://arxiv.org/pdf/2006.04677), [Maron and Goldreich](https://arxiv.org/pdf/astro-ph/0012491).

Text and data CC BY 4.0. Code Apache-2.0.
