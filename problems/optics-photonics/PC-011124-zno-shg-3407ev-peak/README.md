# PC-11124 · Propagation factors for the 3.4048 eV donor candidate in ZnO second harmonic generation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011124/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14734#issuecomment-8214855096) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/294b33e6eb40c27d34f55708148fcd353460d6c0/problems/optics-photonics/PC-011124-zno-shg-3407ev-peak)

**Partial result.** The slab factor increases the illustrative donor-to-free C intensity ratio from 0.00243 to 0.188. Changing the cut reduces the donor factor to 0.01488 of its original value. Neither comparison excludes a donor contribution.

This tests optical propagation and conventions. I withdraw the exclusion, the claim that no new resonance is required and the claimed reproduction of all six panels. No relative likelihood of the microscopic assignments has been established.

The review identified the missing propagation factor, a misattributed angular formula and the use of fitted optical parameters. I recompute both energies, both cuts and all three angle prescriptions.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- M. Lafrentz et al., Second-harmonic generation spectroscopy of excitons in ZnO, Phys. Rev. B 88, 235207 (2013), https://arxiv.org/abs/1308.6219
- M. Lafrentz, Magnetic field induced optical harmonic generation in the semiconductors ZnO and EuX, PhD Dissertation, TU Dortmund (2013), https://doi.org/10.17877/DE290R-5733
- B. Kaminski, New mechanisms of optical harmonic generation in semiconductors, PhD Dissertation, TU Dortmund (2009), https://doi.org/10.17877/DE290R-8469
- M. R. Wagner et al., Effects of strain on the valence band structure and exciton-polariton energies in ZnO, Phys. Rev. B 88, 235210 (2013), https://arxiv.org/abs/1312.0529
- M. Cobet, Ellipsometric Study of ZnO from Multimode Formation of Exciton-Polaritons to the Core-level Regime, PhD Dissertation, TU Berlin (2010), https://doi.org/10.14279/depositonce-2629
- M. H. Kristensen, P. K. Kristensen, K. Pedersen, and E. Skovsen, Fourier transform second harmonic generation for high-resolution nonlinear spectroscopy, Opt. Commun. 482, 126593 (2021), https://doi.org/10.1016/j.optcom.2020.126593 (open-access full text in M. H. Kristensen PhD Dissertation, Aalborg University, 2023, https://doi.org/10.54337/aau561810826)
- W. L. Bond, Measurement of the Refractive Indices of Several Crystals, J. Appl. Phys. 36, 1674 (1965), https://doi.org/10.1063/1.1703106 (Sellmeier coefficients from https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/ZnO/nk/Bond-o.yml and https://raw.githubusercontent.com/polyanskiy/refractiveindex.info-database/main/database/data/main/ZnO/nk/Bond-e.yml)
- M. Fiebig, D. Frohlich, and Ch. Pahlke-Lerch, Phys. Status Solidi (b) 177, 187 (1993) and J. Wrzesinski and D. Frohlich, Phys. Rev. B 56, 13087 (1997) (polariton parameter tables verified in Lafrentz 2013 Table 5.1 and Wagner 2013 Table II)
- W. R. L. Lambrecht et al., Phys. Rev. B 65, 075207 (2002) (effective masses cited in Lafrentz 2013 Sec. VI)
- N. Bloembergen and P. S. Pershan, Phys. Rev. 128, 606 (1962) and D. C. Haueisen and H. Mahr, Phys. Rev. B 8, 734 (1973)
