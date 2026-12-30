# PC-15763 · Restored large-size trials and sampling sensitivity of logarithmic-relaxation fractions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015763/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13888#issuecomment-8208934996) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0dd467c8160178e0d0eb30846f6469105e3bfb7c/problems/statistical/PC-015763-coulomb-to-log-sphere-minima)

**Partial result.** The restored 360 random hit reverses the basin-weighted log-fit ranking in favor of a power law. The equal-weight proxy also favors power. At 300 one hopping trial succeeded. The 352 random trials across 300, 360 and 400 have one hit, giving a 0.13247 lower-tail probability at a one-percent floor.

Partial empirical reanalysis. The equal-weight asymptotic law and the global defect phases remain undetermined. I withdraw the exponential theorem and the claimed rejection of a one-percent floor.

The revision restores the missing random and hopping hits, separates the sampling measures, and includes a conditional counting inequality that states the missing hypotheses.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py with the Python standard library. See [output](verification_output.txt). The script reanalyzes the earlier table and archived step 162. It does not regenerate the landscapes. Previous theoretical and numerical suites are available in the linked prior version.

## Sources

- Amore, Figueroa & Ramos, The logarithmic energy problem on the unit sphere, J. Stat. Phys. 193, 67 (2026), https://arxiv.org/abs/2512.12416
- Amore, Figueroa & Ramos, Thomson problem: new insights and enumerations, J. Stat. Phys. 192, 132 (2025), https://arxiv.org/abs/2506.08398
- Bowick, Cacciuto, Nelson & Travesset, Crystalline particle packings on a sphere with long-range power-law potentials, Phys. Rev. B 73, 024115 (2006), https://arxiv.org/abs/cond-mat/0509777
- Calef, Griffiths & Schulz, Estimating the number of stable configurations for the generalized Thomson problem, J. Stat. Phys. 160, 239 (2015), https://arxiv.org/abs/1504.00637
- Mehta, Chen, Chen, Kusumaatmaja & Wales, Kinetic transition networks for the Thomson problem and Smale's seventh problem, Phys. Rev. Lett. 117, 028301 (2016), https://arxiv.org/abs/1605.08459
- Cambridge Cluster Database Thomson and Thomson2 tables (Wales & Ulker, Phys. Rev. B 74, 212101 (2006); Wales, McKay & Altschuler, Phys. Rev. B 79, 224115 (2009)), https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html and https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson2/table.html
