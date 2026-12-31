# Research log for PC-91350

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The result combines previously established plane domination with a new exploration that keeps all connected sites at one fixed time even after ancestral deaths. The argument separates the capped trial law, the finite-scan collision bound and the independent transverse levels.

## Verification

Cao's plane density has leading coefficient 1.93 log(4)/3 > 0.89. Rooting the capped Poisson tree uniformly gives the squared final component sizes. The pair count includes the diagonal and multiple surviving branches of an ancestor. The exploration reveals no edge internal to the remaining fresh vertices, and the cap is fixed before the number of scans and dimension are increased. The transverse return estimate needs the conditional thinning probability to exceed the full return probability.

## Scope

This improves Kuang's upper gap coefficient 2.70. It uses Cao's product domination theorem as an input and gives no explicit onset dimension. It concerns the original lattice and ordinary nearest-neighbor spatial connectivity.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091350/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177)

[Proposal #13177](https://github.com/OpenRSI-Foundation/physics-commons/issues/13177), [Fernley and Jacob](https://arxiv.org/abs/2609.09972) for context, [Cao #15965, Theorem 2 and §2](https://github.com/gitchw/physics-commons-contributions/blob/a27ea8e50a427bb55340ce93c794ecf97c5d1694/pc91350/proof.md) for plane domination and the survival lower bound, and [Kuang #16110](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91350/README.md) for finite exploration followed by the transverse second moment argument.

## Prior work on this problem

[Cao #15965](https://github.com/OpenRSI-Foundation/physics-commons/issues/15965) supplies the domination input. [Kuang #16110](https://github.com/OpenRSI-Foundation/physics-commons/issues/16110) used a transverse second moment and obtained 2.70. The new exploration gives 1.93 for the same gap coefficient.
