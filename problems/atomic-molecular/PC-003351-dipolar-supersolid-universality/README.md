# PC-3351 · A closed correction to the smooth-phase exponent in a coupled Gaussian supersolid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003351/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13619#issuecomment-8204991830) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/67db55f58bcbbc4929f1d8c66a13154c248a5a4f/problems/atomic-molecular/PC-003351-dipolar-supersolid-universality)

**Partial result.** At zero strain-density coupling the product 2π K_eff η exceeds one by z ρ_n / (ρ_s h²) for positive normal and superfluid densities. The displacement correlation and dislocation cost probe different contractions of the same kernel.

This is a Gaussian long-wavelength result. I withdraw the exponent bound, universal critical exponent, material-specific crossover peak and shift, and the numerical determination of the critical mass. The dysprosium universality class remains open.

Motivated by the propagator check in review, the revision evaluates both angular integrals and gives the sign and size of the correction within the specified family.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2411.18395 (W. Kirkby, H. Salman, T. Gasenzer, and L. Chomaz, Phys. Rev. Res. 7, 023248 (2025))
- https://arxiv.org/abs/2306.04794 (P. B. Blakie, L. Chomaz, D. Baillie, and F. Ferlaino, Phys. Rev. Res. 5, 033161 (2023))
- https://arxiv.org/abs/2212.07607 (J. C. Smith, D. Baillie, and P. B. Blakie, Phys. Rev. A 107, 033301 (2023))
- https://arxiv.org/abs/2004.12577 (P. B. Blakie, D. Baillie, L. Chomaz, and F. Ferlaino, Phys. Rev. Res. 2, 043318 (2020))
- https://arxiv.org/abs/2012.06569 (J. Hofmann and W. Zwerger, Phys. Rev. Res. 3, 013088 (2021))
- https://arxiv.org/abs/2407.09177 (A. B. Steinberg, F. Maucher, S. V. Gurevich, and U. Thiele, Phys. Rev. Res. 7, L032044 (2025))
- https://arxiv.org/abs/2610.12511 (W. K. Wong, 2026)
