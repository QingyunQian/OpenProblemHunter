# PC-15570 · A joint-cut dark-sector witness with DES-Dovekie data and a matched null-model audit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015570/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8212799837) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/11be4a60b19d4213c6a6ce482298d007782af604/problems/cosmology/PC-015570-dadb-dark-fifth-force-test)

**Partial result.** With the public 1820-object data and inverse covariance, a constrained fit yields chi-square 1644.517. The historical LCDM convention gives 1652.653 but the matched static-field limit gives 1649.375. The nominal three-extra-parameter AIC contrast therefore changes sign with the baseline convention.

This is a feasible-point comparison for a compressed likelihood and two proxy cuts. I withdraw all posterior percentages, intervals, exclusion and global-optimality claims. No converged sampler result is used.

The previous supernova likelihood used synthetic central values. The new programs read the collaboration files, perform multistart constrained optimization and check a matched LCDM limit with the same background integrator.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Place DES-Dovekie_HD.csv and STAT+SYS.npz from the fixed release in one directory. Use a single BLAS thread. Run python3 -B witness.py /path/to/data and python3 -B profile.py /path/to/data for the fixed-point and search checks. Compare [witness.txt](witness.txt) and [profile.txt](profile.txt). Search trajectories may vary. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2607.16191 (Khoury, Lin & Trodden 2026, Cosmological Evidence for Dark Axion-Dark Baryon Interactions from Apparent Phantom Crossing)
- https://arxiv.org/abs/2503.16415 (Khoury, Lin & Trodden 2025, Phys. Rev. Lett. 135, 181001, Apparent w < -1 and a Lower S_8 from Dark Axion and Dark Baryons Interactions)
- https://arxiv.org/abs/2610.24618 (Desmond & Ferreira 2026, Galactic warps constrain equivalence-principle violation in the dark sector)
- https://arxiv.org/abs/2611.12792 (Sapone & Arratia 2026, Coupled dark energy and apparent phantom crossing: a potential-independent lower bound)
- https://arxiv.org/abs/2607.28564 (Adhikari et al. 2026, Dark Matter Constraints from Small-Scale Cosmic Structure)
- https://arxiv.org/abs/2503.14738 (DESI Collaboration 2025, Phys. Rev. D 112, 083515, DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints)
- https://arxiv.org/abs/1808.05724 (Chen, Huang & Wang 2019, JCAP 02 (2019) 028, Distance Priors from Planck Final Release)
- https://arxiv.org/abs/2511.07517 (DES Collaboration, Popovic et al. 2025, DES-Dovekie SN Ia reanalysis)

[DES-Dovekie data release, fixed version](https://github.com/des-science/DES-SN5YR/tree/c9a4fcafc4cbd19bd750dee47fc76194a45c181f/4_DISTANCES_COVMAT)
