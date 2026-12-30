# PC-13904 · A wall threshold for dynamical instability of chiral current-supported loops

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013904/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14233#issuecomment-8210783462) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/40e6bb78bf002fbb21e4acbaed4749e63e55e41b/problems/high-energy/PC-013904-monopole-core-axion-string-vortons)

**Partial result.** Correcting the worldsheet null speed gives the instability condition 16 m²(1+η) < (3η+2)³(η+2) for each in-plane mode m ≥ 2 in the stated thin-wall model. Mode 2 destabilizes at η ≈ 0.4531133 without drag. Below threshold it is the largest real root that grows under weak radial drag.

Partial solution for a fixed-tension chiral loop and quasistatic wall. No microscopic production probability or universal post-confinement fate is established. The original all-mode gyroscopic stability claim is withdrawn.

The reviewer supplied the sign correction and cubic. I derive the corrected action expansion, the analytic threshold for every harmonic, the vertical sign, and the separate weak-drag and coalescing-root laws.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py with SymPy for the [replacement tests](verification_output.txt). The prior four suites are historical only. This script checks the null speed expansion, determinant, discriminant, root isolation, all 59 stated harmonics and the small-drag displacements.

## Sources

- https://arxiv.org/abs/2606.16445
- https://arxiv.org/abs/2010.02763
- https://arxiv.org/abs/2412.12259
- https://arxiv.org/abs/2102.05412
- https://arxiv.org/abs/2010.15848
- https://arxiv.org/abs/2310.01476
- https://arxiv.org/abs/hep-th/0203154
- https://pdg.lbl.gov/2026/reviews/rpp2026-rev-axions.pdf
