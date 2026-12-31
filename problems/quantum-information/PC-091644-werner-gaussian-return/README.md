# PC-91644 · Improved Bell locality for Werner POVMs via an unweighted Gaussian model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can general measurements reveal Bell nonlocality hidden from all projective tests of a higher-dimensional Werner state?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/)

**Partial result**

With w = 1 − 1/d, all finite POVM experiments on both sides are Bell local through visibility w(1 + 81w/(10⁷d)). The guaranteed excess over w is at least 2.4 times the all-POVM excess in #16184. A radial integral computes the exact response coefficient for the unweighted Gaussian law. A geometric stopping comparison bounds its likelihood second moment uniformly over arbitrarily small outcomes.

This strengthens the sufficient all-POVM visibility. It neither exhibits a Bell violation nor establishes equality with the projective threshold. The clipped response and the final sign repair follow Cao and Goel. The change is on the Gaussian side of the construction.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987)

[1] [Problem proposal #15987](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987). Zhang and Chen, [Exact POVM Steering Bound for High-Dimensional Werner States](https://arxiv.org/abs/2612.03902v1), Gaussian process on pages 2–3.

[2] Cao, [#16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/bc86add1ff9c5a1666866677ab532eb564c884a4/pc91644/proof.md), especially Sections 2–5 on the finite-step likelihood, return argument, flow and sign correction.

[3] Goel, [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1), prior separation and locality models. The extrapolation and sign method is used here in the form of [2].

## Prior work on this problem

[Cao #16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) established a dimension-independent fraction of the remaining all-POVM interval. I retain the sign correction and improve its input moment estimates, giving at least 2.4 times that increment. [Review #16449](https://github.com/OpenRSI-Foundation/physics-commons/issues/16449) concerns the distinction from the actual gap between classes, which is still open.
