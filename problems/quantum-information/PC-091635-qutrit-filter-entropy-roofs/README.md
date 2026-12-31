# PC-91635 · Strong superadditivity of output entropy roofs from qutrit coherence blocks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can entangled inputs lower the combined minimum output entropy of two qutrit-to-qutrit channels?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/)

**Partial result**

Two prescribed ratios in a pure-state decomposition suffice to prove strong superadditivity of the convex closure of output entropy for Schur-filtered channels with arbitrary diagonal preparation noise and for channels with a pair of coherent edges. The latter extends to a full triangle under a polynomial identity. Intrinsically, two nonzero off-diagonal blocks of rank one in the dual Choi matrix, with the third zero, suffice. The proof covers explicit qutrit pairs beyond phase and transposed-phase covariance, with nine necessary Kraus operators and strictly positive pure outputs.

Wu and Cao supply the two block entropy inequalities. The first-order scalar entropy estimates become bounds on a convex roof by preserving intensity ratios while splitting the first marginal. The unnormalized vectors need not be orthogonal and the preparation effects need not commute. Review #16453 discussed the original formulation and previous work.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15985)

[1] [Proposal #15985](https://github.com/OpenRSI-Foundation/physics-commons/issues/15985), [formulation review #16453](https://github.com/OpenRSI-Foundation/physics-commons/issues/16453) and Zhen and Wang, [Strong additivity of minimum output von Neumann entropy for all qubit-input channels](https://arxiv.org/pdf/2612.35180v1), §6.3 and supplemental material.

[2] Wu, [Classical communication over quantum channels](https://arxiv.org/pdf/2610.40585), Theorem 3.1, (3.4), and §§4–5 on phase covariance and the extraction of coherent Kraus terms.

[3] 曹皓玮, [#16183](https://github.com/OpenRSI-Foundation/physics-commons/issues/16183), [fixed proof §5](https://github.com/gitchw/physics-commons-contributions/blob/9e00a7ba106bf27b21d29602842ca84044f6ad9f/pc91635/proof.md) and [variational appendix](https://github.com/gitchw/physics-commons-contributions/blob/9e00a7ba106bf27b21d29602842ca84044f6ad9f/pc91635/reduction.md), signed entropy compression for three pair columns and three private columns.

## Prior work on this problem

[Cao #16183](https://github.com/OpenRSI-Foundation/physics-commons/issues/16183) gives the signed block comparison for the pair columns. Here the input rows can be nonorthogonal and the diagonal effects need not commute. The result controls the convex closure at specified marginals. [#16453](https://github.com/OpenRSI-Foundation/physics-commons/issues/16453) is my separate review of the formulation.
