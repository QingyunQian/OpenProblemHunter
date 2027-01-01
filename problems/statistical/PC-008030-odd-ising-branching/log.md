# Research log for PC-8030

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The obstruction is the sign of the Taylor error at negative overlaps. Moving the expansion point to the self-overlap permits a matrix inequality. A common perturbation transfers vector-spin synchronization to the constrained cascade. After shifting the tangent back, the cascade probabilities make the accumulated cost tend to zero. The proof includes the selection of correlated inputs and a rounding step for soft outputs.

## Verification

The sign of the cross term is the negative of the replica remainder. Panchenko's (88)–(89) apply to a limiting exchangeable Gram array only after the common perturbation. A block test on $(v,-v)$ then gives the upper matrix bound. The Schur expansion keeps a factor $p-1$ on the pure self-overlap term. The row-mass estimate uses the sum of $(2j+1)2^{-j}$, which is six. I checked the tilted root expectation, the cancellation of the external field and the ordering of the tolerance, mesh, temperature and system-size limits.

## Scope

The algorithm class uses the Huang–Sellke correlation and overlap-concentration convention. The proof covers finite mixtures, Ising outputs for finite endpoint derivative, and the regular tensor mixtures for soft outputs. It establishes the obstruction, independently of achievability or optimizer existence. A separate preprint by Demin (Zenodo 25771199) covers prediction and several algorithm classes. The final section distinguishes its conclusions from this geometric branching bound.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008030/)

[PC-008030](https://openrsi.foundation/openrsi-physics/commons/p/PC-008030/) · [Huang and Sellke, arXiv:2110.07847, §§2–4 and 6](https://arxiv.org/abs/2110.07847) · [Panchenko, arXiv:1512.04441, Theorems 3–4](https://arxiv.org/abs/1512.04441) · [Chen, Dafnis and Paouris, arXiv:1306.2410](https://arxiv.org/abs/1306.2410) · [Huang and Sellke, spherical result](https://arxiv.org/abs/2303.12172) · [Chen, Huang and Marwaha, 2026](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.APPROX/RANDOM.2026.78) · [Demin, Zenodo 25771199](https://doi.org/10.5281/zenodo.25771199)

## Revision · 2027-01-01 06:31:18 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17042#issuecomment-8270927976)

Restored excerpts from the contributing turn, including the original research queries, progress messages, file times and the coordinating session’s readout of the manuscript. The export distinguishes file timestamps and turn bounds from the original minute notes. It contains no invented item times.

Whole problem
