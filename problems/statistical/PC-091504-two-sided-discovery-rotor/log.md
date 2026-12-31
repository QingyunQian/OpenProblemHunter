# Research log for PC-91504

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof uses the earlier signed cut argument and frequency estimates in their original ordering. It changes the encoding of discovery times and the count of marked matchings. Applying the flux identity transfers the resulting entropy bound to the gauge of the deterministic limit.

## Verification

The two end edges of a shortest path are distinct for D≥2. Each saves one unit in the width of the time difference. An initial label is recorded at every endpoint used in that refinement. The white-site collision events use disjoint destination indicators, so the negative covariance bound applies. The four displayed cost bounds total less than 0.882, and the two final entropy tests have strict margins.

## Scope

The common-circuit flux transfer and cycle frequency estimates are attributed to earlier work. The changes are the two-ended ordering constraints for discovery times and a negative-dependence estimate for marked matchings. The axial estimate assumes a regular point with that normal.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682)

[Proposal #14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682), [Bou-Rabee and Peres](https://arxiv.org/abs/2608.23545), Lemma 2.1 and passage convergence, [Kuang #16090](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504/README.md) for the cut and flux arguments, [Cao #16339](https://github.com/gitchw/physics-commons-contributions/blob/2776a29e7b0db70119514fdf7a1d5556deac409e/pc91504/proof.md) for the marked-cycle injection, frequency bounds in §4 and entropy-to-support argument in §§6–7.

## Prior work on this problem

[Kuang #16090](https://github.com/OpenRSI-Foundation/physics-commons/issues/16090) gave the flux and cut method. [Cao #16339](https://github.com/OpenRSI-Foundation/physics-commons/issues/16339) used last exits to obtain 1.88. Two refinements of the entropy estimate now yield a strict lower bound of 1.95.
