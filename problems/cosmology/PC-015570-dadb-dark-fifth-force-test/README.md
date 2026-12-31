# PC-15570 · Matched uncoupled and weakly coupled witnesses under two proxy cuts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015570/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14383#issuecomment-8232841663) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/cosmology/PC-015570-dadb-dark-fifth-force-test)

**Partial result.** With the same compressed likelihood, the reviewer’s c=0 point gives χ²=1643.90958 and a local refinement 1643.90895. A feasible c=0.0005 point gives 1643.82302. Against matched ΛCDM at 1649.37509 the pointwise Δχ² values for the refined pair are −5.466 and −5.552, nominal AIC contrasts −1.466 and +0.448.

The nonzero witness beats the specified uncoupled point by a small amount. No global optimum, preference for a coupling, posterior constraint or validated fifth-force exclusion is inferred.

I include the reviewer’s zero-coupling control, remove the artificial 0.002 search floor, and refine nuisance coordinates on both sides of the comparison.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Use Python 3, NumPy, SciPy and a single BLAS thread. Place DES-Dovekie_HD.csv and STAT+SYS.npz in DIR as in the sources. Run python3 witness.py DIR, python3 zero.py DIR and python3 refine.py DIR. Compare [matched null](witness.txt), [fixed inputs](zero.txt) and [local refinements](refine.txt). The old profile.py uses a restricted domain.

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
