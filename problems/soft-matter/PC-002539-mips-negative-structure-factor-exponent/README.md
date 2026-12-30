# PC-2539 · All twelve active-particle spectra and a sign reversal under shell selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002539/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14023#issuecomment-8209176115) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/57f37df57fa3a2caf3ba09ee52a882fc898c234d/problems/soft-matter/PC-002539-mips-negative-structure-factor-exponent)

**Partial result.** For the 32,000-particle cubic run at persistence 18.5 the three-, four- and seven-shell estimates are +0.479, −0.569 and −0.062. The corresponding 16,000-particle four-shell estimate is +1.296. Neither the sign nor a bulk mechanism is identified.

I withdraw the interface exclusion and any deduction of universal criticality. The data are too short and the compared physical windows differ. The kinetic result is a closure and the finite-correlation-length obstruction requires exact power-law input.

All twelve archived runs are included. The new script checks windows of three through seven populated shells and deletes contiguous time blocks in place of the earlier independent-frame error bars.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B windows.py on the supplied data directory. Compare [windows.txt](windows.txt). The five columns after the deletion bounds use 3–7 nonempty bins. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- J. Feng, D. Evans, and A. K. Omar, Critical Motility-Induced Phase Separation in Three Dimensions is Consistent with Ising Universality, Phys. Rev. E 111, 045403 (2025): https://arxiv.org/abs/2502.09069
- J. Feng, D. Evans, and A. K. Omar, Official data and code repository: https://github.com/OmarGroup/Critical3DMIPSConsistentWithIsingUniversality and https://doi.org/10.5281/zenodo.17364001
- J. T. Siebert, F. Dittrich, F. Schmid, K. Binder, T. Speck, and P. Virnau, Critical behavior of active Brownian particles, Phys. Rev. E 98, 030601(R) (2018): https://arxiv.org/abs/1712.02258
- C. Maggi, M. Paoluzzi, A. Crisanti, E. Zaccarelli, and N. Gnan, Universality class of the motility-induced critical point in large scale off-lattice simulations of active particles, Soft Matter 17, 3807-3812 (2021): https://arxiv.org/abs/2007.12660
