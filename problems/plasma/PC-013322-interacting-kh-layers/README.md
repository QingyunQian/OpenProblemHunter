# PC-13322 · Sign changes in a planar reversal-arc comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013322/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13794#issuecomment-8206812272) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b1d29ad55f58c80ee88eef11cb998bc0d859f618/problems/plasma/PC-013322-interacting-kh-layers)

**Partial result.** Across three paired runs the late near-minus-far contrast changes sign with field and its early-adjusted version changes sign with phase. The divergence-free in-plane geometry itself rules out exact nonuniform spherical polarization.

Restricted two-dimensional comparison. The spacing differences cannot identify a causal interaction effect or settle the 3D problem.

The review proposed the two perturbations. I reproduced both, proved the flux-function obstruction and removed the general interaction claim.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy and compare [check.txt](check.txt). The final contrast is marked missing when the early arcs are absent. This reporting change leaves the six run histories unchanged.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013322/)

[Ruffolo et al. on shear driving](https://arxiv.org/abs/2009.06537), [pressure-balance domains](https://arxiv.org/abs/2110.08506), [review section 3.4](https://link.springer.com/article/10.1007/s11214-026-01296-5).

Text and data CC BY 4.0. Code Apache-2.0.
