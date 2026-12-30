# PC-13647 · Half-sum and increment alignments in a finite conditional turbulence ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013647/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14341#issuecomment-8211918093) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0bd43d964d856912361e917857587551fe965878/problems/fluid-dynamics/PC-013647-ensemble-strain)

**Partial result.** At the first of seven snapshots the compressive share is 0.489 for the uncertainty half-sum and 0.348 for the increment. At the last it is 0.406 and 0.410. Compression has the largest half-sum share at every sampled lag.

A 48-cubed low-Reynolds-number experiment without an identifiable constant-flux range. No inertial-range conclusion.

I reran the 32-member experiment and added the missing half-sum in the same two-point frame, distinguishing energy fractions from angle distributions.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py to check [statistics](statistics.json) against [output](check.txt). Run python3 -B verify.py --full --save rerun.json for the complete calculation, with NumPy, SciPy, GNU C++17 and FFTW single precision. Floating trajectories are platform sensitive.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013647/)

- [Vela-Martín, The uncertainty cascade in isotropic turbulence](https://doi.org/10.1017/jfm.2025.10685)
- [Ge, Rolland and Vassilicos, The production of uncertainty in three-dimensional Navier–Stokes turbulence](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CF8F386F2EF2EE088CFE6CBE6E2857EE/S0022112023009679a.pdf/production_of_uncertainty_in_threedimensional_navierstokes_turbulence.pdf)
- [Ge, Rolland and Vassilicos, two-point uncertainty transfers](https://arxiv.org/pdf/2507.07314)
