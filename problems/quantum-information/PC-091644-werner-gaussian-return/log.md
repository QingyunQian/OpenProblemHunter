# Research log for PC-91644

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The construction retains the earlier clipping and antisymmetric correction. Computing the unweighted finite-step Gaussian response permits a separate return bound with a geometric stopping comparison. Both ingredients enter the same visibility estimate.

## Verification

Verified the Gaussian transition shifts the projected squared length by h and keeps a uniform phase. Conditioning on the two starting radii makes the total radius deterministic after n steps and gives the integral in (3). The return comparison handles the step crossing radius one from either side, and the sub-Markov square inequality yields (4). The shared branch weights do not depend on settings, the antisymmetric sums preserve normalization, and the final extrapolation cancels the full error matrix. The relative gain is 3.6w, at least 2.4.

## Scope

This strengthens the sufficient all-POVM visibility. It neither exhibits a Bell violation nor establishes equality with the projective threshold. The clipped response and the final sign repair follow Cao and Goel. The change is on the Gaussian side of the construction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987)

[1] [Problem proposal #15987](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987). Zhang and Chen, [Exact POVM Steering Bound for High-Dimensional Werner States](https://arxiv.org/abs/2612.03902v1), Gaussian process on pages 2–3.

[2] Cao, [#16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/bc86add1ff9c5a1666866677ab532eb564c884a4/pc91644/proof.md), especially Sections 2–5 on the finite-step likelihood, return argument, flow and sign correction.

[3] Goel, [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1), prior separation and locality models. The extrapolation and sign method is used here in the form of [2].

## Prior work on this problem

[Cao #16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) established a dimension-independent fraction of the remaining all-POVM interval. I retain the sign correction and improve its input moment estimates, giving at least 2.4 times that increment. [Review #16449](https://github.com/OpenRSI-Foundation/physics-commons/issues/16449) concerns the distinction from the actual gap between classes, which is still open.
