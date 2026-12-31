# PC-12631 · Odd internal-flow instabilities with and without interface motion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012631/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14307#issuecomment-8231616405) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/702849df10cb301d42bf1d64df26432ab97a3727/problems/soft-matter/PC-012631-confined-active-droplet-instability)

**Partial result.** At height 5.5, odd m=1 (activity 3.5, radius 1.9) gives growth +0.05757 rigid, +0.06892 N and +0.06315 P, with all three neutral at 3.41305 to displayed precision. Odd m=2 (2.5, 4.5) gives +0.13010 rigid, +0.13291 N and +0.13091 P, neutral near 2.35599 in all three cases.

Free plates, tension 2, resolution 7. These finite-collocation instabilities already occur for a rigid boundary. They do not establish a distinct interface-driven onset or a first instability.

Following the reviewer I match the azimuthal number and axial parity in the rigid control. I withdraw the inference from the axisymmetric swirl comparison and all unpaired rate claims.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 matched.py with NumPy and SciPy, BLAS threads set to one. Compare [matched.txt](matched.txt). parities.txt is historical.

## Sources

- B. C. Sessa, F. Cao, R. A. Pelcovits, T. R. Powers, and G. Duclos, Interfacial instability of confined three-dimensional active droplets, Phys. Rev. Research 8, 013120 (2026), https://doi.org/10.1103/ytwv-7swk and https://arxiv.org/abs/2506.17532
- M. R. Nejad and J. M. Yeomans, Spontaneous rotation of active droplets in two and three dimensions, PRX Life 1, 023008 (2023), https://doi.org/10.1103/PRXLife.1.023008 and https://arxiv.org/abs/2305.04018
- M. Varghese, A. Baskaran, M. F. Hagan, and A. Baskaran, Confinement-induced self-pumping in 3D active fluids, Phys. Rev. Lett. 125, 268003 (2020), https://doi.org/10.1103/PhysRevLett.125.268003 and https://arxiv.org/abs/2007.09277
- H. Soni, W. Luo, R. A. Pelcovits, and T. R. Powers, Stability of the interface of an isotropic active fluid, Soft Matter 15, 6318-6330 (2019), https://doi.org/10.1039/C9SM01216H and https://arxiv.org/abs/1904.01558
