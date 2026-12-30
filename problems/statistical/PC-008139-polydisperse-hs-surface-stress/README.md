# PC-8139 · Conditional strain attribution and sensitivity to the assumed mold radius

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008139/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13544#issuecomment-8204732876) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dae1ffb8fc5f88acb0c1aeb047331ce5c81b6a8e/problems/statistical/PC-008139-polydisperse-hs-surface-stress)

**Partial result.** The reported estimator A implies a strain share of 0.9505 before radius uncertainty. Under its fitted linear slopes and independent bounded radius errors of 0.01 the deterministic interval is [0.864,1.037]. The radius law is assumed.

I withdraw independent FMT-DFT confirmation and the induction bracket. No converged two-sided strain experiment or calibrated optimal radius is claimed.

The review identified the unconverged slab gradients and zero growth counts. The revision isolates the thermodynamic identity and supplies a conditional sensitivity calculation.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 standard library. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- A. Castagnede, L. Filion, and F. Smallenburg, "Freezing line of polydisperse hard spheres via direct-coexistence simulations", J. Chem. Phys. 163, 134121 (2025): https://arxiv.org/abs/2505.14360
- A. Castagnede, L. Filion, and F. Smallenburg, Supporting Zenodo dataset (FIG4, FIG5, FIG6, FIG7, FIG9): https://doi.org/10.5281/zenodo.15470568
- M. de Jager, C. Vega, P. Montero de Hijes, F. Smallenburg, and L. Filion, "Statistical mechanics of crystal nuclei of hard spheres", J. Chem. Phys. 161, 184501 (2024): https://arxiv.org/abs/2407.04394
- S. Auer and D. Frenkel, "Suppression of crystal nucleation in polydisperse colloids due to increase of the surface free energy", Nature 413, 711-713 (2001): https://ir.amolf.nl/pub/1158
- M. Oettel, S. Gorig, A. Hartel, H. Lowen, M. Radu, and T. Schilling, "Free energies, vacancy concentrations and density distribution anisotropies in hard-sphere crystals: A combined density functional and simulation study", Phys. Rev. E 82, 051404 (2010): https://arxiv.org/abs/1009.0613
- A. Hartel, M. Oettel, R. E. Rozas, S. U. Egelhaaf, J. Horbach, and H. Lowen, "Tension and stiffness of the hard sphere crystal-fluid interface", Phys. Rev. Lett. 108, 226101 (2012): https://arxiv.org/abs/1203.2857
- J. R. Espinosa, C. Vega, and E. Sanz, "The mold integration method for the calculation of the crystal-fluid interfacial free energy from simulations", J. Chem. Phys. 141, 134709 (2014): https://arxiv.org/abs/1411.7162
