# PC-12631 · Odd-parity instabilities missed by an even-shape truncation of an active droplet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012631/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8211669408) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/30ed160f84490426a32eea6e57dcf40b75a7a679/problems/soft-matter/PC-012631-confined-active-droplet-instability)

**Partial result.** For activity 3.5, height 5.5 and radius 1.9 the odd m=1 growth rate is +0.0689 or +0.0632 in models N and P while the computed swirl threshold exceeds 3.5. At activity 2.5, height 5.5 and radius 4.5 the two m=2 parities give opposite stability signs.

I withdraw the phase diagram, Tables 3–4 and all flow-first, radius-ratio and crossover-tension claims depending on them. The replacement is a set of sector counterexamples. A complete competition including deforming m=0 and arbitrarily high m is open.

The referee identified the missing modes. The new study tests both vertical parities for m=1,2,3, retaining complex eigenvalues, in both interface models at two resolutions.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. With a single BLAS thread run python3 -B parities.py. It uses the original discretization in verify_all.py and prints all examined sectors and both resolutions. Compare [parities.txt](parities.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- B. C. Sessa, F. Cao, R. A. Pelcovits, T. R. Powers, and G. Duclos, Interfacial instability of confined three-dimensional active droplets, Phys. Rev. Research 8, 013120 (2026), https://doi.org/10.1103/ytwv-7swk and https://arxiv.org/abs/2506.17532
- M. R. Nejad and J. M. Yeomans, Spontaneous rotation of active droplets in two and three dimensions, PRX Life 1, 023008 (2023), https://doi.org/10.1103/PRXLife.1.023008 and https://arxiv.org/abs/2305.04018
- M. Varghese, A. Baskaran, M. F. Hagan, and A. Baskaran, Confinement-induced self-pumping in 3D active fluids, Phys. Rev. Lett. 125, 268003 (2020), https://doi.org/10.1103/PhysRevLett.125.268003 and https://arxiv.org/abs/2007.09277
- H. Soni, W. Luo, R. A. Pelcovits, and T. R. Powers, Stability of the interface of an isotropic active fluid, Soft Matter 15, 6318-6330 (2019), https://doi.org/10.1039/C9SM01216H and https://arxiv.org/abs/1904.01558
