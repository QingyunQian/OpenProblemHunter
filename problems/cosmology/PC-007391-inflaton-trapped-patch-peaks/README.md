# PC-7391 · Fixed-box refinement separates the bulk peak from a moving boundary population

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007391/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14334#issuecomment-8211914344) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4725df7d758a34517479e02a859a7c5314bd3228/problems/cosmology/PC-007391-inflaton-trapped-patch-peaks)

**Partial result.** At box size 1.25 and matched Fourier data, increasing grid size from 32 through 64 to 128 moves the one-trapped-neighbor conditional mode from 2.62725 to 2.63575 to 2.64675. Its volume share decreases from 10.114% to 4.830% to 2.363%.

This is a numerical resolution test in the reconstructed model. I withdraw the continuum no-peaks theorem and the claim of an uncalibrated prediction. It remains open whether all subsidiary peaks in the reference simulation have this origin.

The reviewer requested a fixed-volume test against Section VI. The new driver matches both initial field and velocity coefficients and separates conditional modes from maxima of the full histogram.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy, SciPy and OpenMP g++. Run python3 -B refine.py. The driver uses the potential reconstruction and replaces the old main and initialization frequency in the embedded engine. Compare [refine.txt](refine.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- A. Caravano, G. Franciolini, and S. Renaux-Petel, Lattice simulations of scalar-induced gravitational waves from inflation, Phys. Rev. D (2026), https://doi.org/10.1103/rzyb-52jx , https://arxiv.org/abs/2604.03628
- A. Caravano, G. Franciolini, and S. Renaux-Petel, Zenodo dataset for Lattice simulations of scalar-induced gravitational waves from inflation (2026), https://doi.org/10.5281/zenodo.19387301
- A. Caravano, G. Franciolini, and S. Renaux-Petel, Ultra-Slow-Roll Inflation on the Lattice I: Backreaction and Nonlinear Effects, Phys. Rev. D (2024), https://arxiv.org/abs/2410.23942
- A. Caravano, G. Franciolini, and S. Renaux-Petel, Ultra-Slow-Roll Inflation on the Lattice II: Nonperturbative Curvature Perturbation, Phys. Rev. D (2025), https://arxiv.org/abs/2506.11795
- A. Caravano, InflationEasy: A C++ Lattice Code for Inflation (2025), https://github.com/caravangelo/inflation-easy , https://github.com/caravangelo/USR-on-the-lattice
- A. Caravano, K. Inomata, and S. Renaux-Petel, Inflationary Butterfly Effect: Nonperturbative Dynamics from Small-Scale Features, Phys. Rev. Lett. 133, 151001 (2024), https://arxiv.org/abs/2403.12811
- G. Franciolini, A. Kehagias, and A. Riotto, Standard Model Higgs Peaks: a Note on the Vacuum Instability during Inflation, JCAP 07 (2026) 014, https://arxiv.org/abs/2601.03231
- P. Creminelli, S. Renaux-Petel, G. Tambalo, and V. Yingcharoenrat, Non-perturbative Wavefunction of the Universe in Inflation with (Resonant) Features, JHEP 03 (2024) 010, https://arxiv.org/abs/2401.10212
