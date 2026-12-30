# PC-1652 · Projected stress and a screened infrared test in polar turbulence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001652/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14161#issuecomment-8210003278) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d4dbaab6fbd4af7dd53c379307a72c0d649c55c/problems/fluid-dynamics/PC-001652-polar-spectra)

**Partial result.** The conditional infrared power is cubic when projected stress has a finite nonzero limit. The moving-peak window measures a crossover and cannot establish a varying scaling exponent.

Conditional infrared law and finite-window measurements. No new asymptotic regime has been established from the peak.

Martínez-Prat et al. previously obtained the screened cubic law. I isolate the polar stress test and show why the moving maximum cannot diagnose a scaling exponent.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy on the supplied curves.npz. To regenerate the simulations use sh regenerate.sh as in the original version and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001652/)

- [Active Turbulence](https://arxiv.org/abs/2104.02122), motivation and polar versus nematic hydrodynamics.
- [Andersen et al., Symmetry-restoring crossover from defect-free to defect-laden turbulence in polar active matter](https://arxiv.org/abs/2209.10916), polar regimes and spectra.
- [Scaling regimes of active turbulence with external dissipation](https://arxiv.org/abs/2101.11570), influence of the environment on nematic spectra.
- [Intermittency, fluctuations and maximal chaos in an emergent universal state of active turbulence](https://arxiv.org/abs/2207.12227), one-field comparison.

[Martínez-Prat et al.](https://arxiv.org/abs/2101.11570)
