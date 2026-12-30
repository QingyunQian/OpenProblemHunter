# PC-14722 · Conditional transport exponents in two static layered fields

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014722/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14294#issuecomment-8211263235) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0cfd3e433539f7319873fc04ca65d04228c08ad0/problems/plasma/PC-014722-transport-geometry)

**Partial result.** For relativistic test particles with isotropic elastic resets, two solenoidal random layer families at the same mean and rms field have leading transverse-to-parallel ratios (1−m²)/2 and (r_g/λ)²/m⁴ at fixed guide fraction 0<m<1, small r_g/λ and short mean free path λ compared with the layer scale. Kinetic error bounds and a finite-energy turnover show why a small gyroradius alone fixes neither equality of the energy exponents nor the sign of their difference.

Only the two static one-dimensional unit-magnitude fields with prescribed isotropic reset clocks are treated. General turbulent scattering and its energy dependence remain open.

The matched fields complement the isotropic and numerical studies cited below. I explicitly separate the sensitivity identity from predictive model inputs and add a finite-band exclusion inequality.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy with sph_harm_y. Compare [check.txt](check.txt). The additional inequalities in the response to review are analytic.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014722/)

[Verscharen et al.](https://discovery.ucl.ac.uk/id/eprint/10226078/1/verscharen_etal26.pdf) review transport in tangled fields. [Xu and Yan](https://arxiv.org/abs/1307.1346) study compressible MHD turbulence and Mach-number dependence. [Pucci et al.](https://arxiv.org/abs/2610.13865) find a rigidity-dependent ratio and low-rigidity flattening for isotropic magnetic turbulence. Here the field orientation statistics are varied at fixed rms and scattering law, with explicit kinetic error bounds for two anisotropic geometries.

Text and data CC BY 4.0. Code Apache-2.0.
