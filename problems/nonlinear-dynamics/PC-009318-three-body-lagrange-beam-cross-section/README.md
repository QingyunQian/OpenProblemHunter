# PC-9318 · Resolved three-body scattering branches and a finite-aperture bound on omitted core flux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009318/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13648#issuecomment-8205228147) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2ed34a80af10df67cd45201d31977821101ded78/problems/nonlinear-dynamics/PC-009318-three-body-lagrange-beam-cross-section)

**Partial result.** Including the five preimages supplied by the reviewer, the detected sums at B2, B4, B5 and B6 become 2.327612, 25.50996, 14.91257 and 80.36918. The contribution from an entire unexamined core is bounded for angular averages, with no comparable pointwise guarantee.

Numerical regular branches only. Completeness, a pointwise error for the full density, global support, the singularity classification and the shadow coefficient remain open.

The previous precision and occupancy claims are withdrawn. The new search credits the five added seeds, refines all roots in the four affected rows and supplies an independent core sweep. Shadow scaling is only a heuristic.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 and g++ with C++17. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/1910.05871
- https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf
