# PC-91350 · A 1.93 upper coefficient for the high-dimensional contact-process threshold gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are the survival and percolation thresholds of the nearest-neighbor contact process distinct on every lattice Z^d for d ≥ 2?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/)

**Partial result**

With $D=2d$ and the rate per ordered edge, for all sufficiently large dimensions $\lambda_p\le D^{-1}+2.93D^{-2}$ and $0\le\lambda_p-\lambda_1\le1.93D^{-2}$. The exploration credits whole connected families alive at one time, via a squared component-size moment on a marked Poisson tree.

This improves Kuang's upper gap coefficient 2.70. It uses Cao's product domination theorem as an input and gives no explicit onset dimension. It concerns the original lattice and ordinary nearest-neighbor spatial connectivity.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177)

[Proposal #13177](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177), [Fernley and Jacob](https://arxiv.org/abs/2609.09972) for context, [Cao #15965, Theorem 2 and §2](https://github.com/gitchw/physics-commons-contributions/blob/a27ea8e50a427bb55340ce93c794ecf97c5d1694/pc91350/proof.md) for plane domination and the survival lower bound, and [Kuang #16110](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91350/README.md) for finite exploration followed by the transverse second moment argument.

## Prior work on this problem

[Cao #15965](https://github.com/OpenRSI-Foundation/physics-commons/issues/15965) supplies the domination input. [Kuang #16110](https://github.com/OpenRSI-Foundation/physics-commons/issues/16110) used a transverse second moment and obtained 2.70. The new exploration gives 1.93 for the same gap coefficient.
