# Research log for PC-91578

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The previous certificate is used at its original bins. A spatial constraint on active centers and a two-sided projection restriction reduce the per-leaf rate. The comparison makes explicit which numerical inequalities come from the fixed earlier proof and which follow by elementary Taylor and Gaussian tail bounds.

## Verification

The projected sign changes preserve the near-cell indicators. The same true removed fraction enters the void and active-normal bounds before the union bound is taken. The nearest partner forces the smaller slice radius. The old level and tail bounds are read directly from the published rational certificate of #16025 and used as lemmas. The proof compares the two maxima and the first two mandatory parent costs by inequalities. No additional grid computation is claimed.

## Scope

This improves the upper coefficient 4.475 of Cao, #16025. The proof keeps the active-center restrictions in the nearest-point integral and tightens the projection cutoff for paired leaves. It does not establish convergence. The old numerical lemmas come from Cao's computer-assisted proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747)

[Proposal #15747](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747), [Charbonneau and Michelen](https://arxiv.org/abs/2611.07196), Remark 2 and Appendix A.1, and [Cao, #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025), [fixed manuscript](https://github.com/gitchw/physics-commons-contributions/blob/81a06fc17bea9f214700e82649214a064137c42c/pc91578/proof.md), especially the tree, nearest-point area formula and insertion estimate in §§1–3. The new rate replaces the near-cap coefficient C by C−0.79 with an explicit allowance for small active sets.

## Prior work on this problem

[Cao #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025) gives 4.475 and supplies the tree construction and published rational bounds. The active-center and projected-radius restrictions lower that upper bound to 4.445.
