# Research log for PC-91640

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument first isolates rectangular amplification and then proves a strict estimate for the orthogonal directions using a moving-base second variation. Projected ternary closure makes the orthogonality test independent of the partner. The explicit example uses both copy types and an additional flat direction.

## Verification

The row-strip and column-strip uses of trace concavity both have the same superadditive sign. A rank-one auxiliary input can be spread to make every block a nonzero multiple of the original input. In the transverse estimate the kernel projection removes double-zero terms, and stationarity in the second space removes the cross terms. For the rectangular example the two contributions at the worst phase give 8/17−(10/51)/8 = 91/204.

## Scope

Soga [2] treated no common copy or a shared fixed side of support. Cao [3] treated a one-sided copy condition on every regular zero direction in one factor. Neither hypothesis holds for the pair in §5. The reduction uses the moving estimate of [2] and curvature comparisons of [1]. Earlier review #16454 discussed the formulation and prior work.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993)

[1] Yang and Gour, [The One Half Threshold for Local Additivity of Rényi Output Entropy](https://arxiv.org/pdf/2612.06433v1), especially Lemmas 6–7, the comparisons in (29) and (43), and §VI on singular inputs.

[2] Yohtaro Soga, [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [pinned materials](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), especially the moving-base lemma, the no-common-copy theorem and the example of §4.

[3] 曹皓玮, [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187), [pinned materials](https://github.com/gitchw/physics-commons-contributions/tree/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640), one-sided copy curvature condition and growth estimate.

[4] Xiaotian Li, [original proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993), and [formulation review #16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454).

## Prior work on this problem

[Soga #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) covers no common copy and provides a moving-base estimate. [Cao #16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) gives a one-sided curvature criterion. Here both sides can have copies alongside noncopy flat directions. [#16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454) is my separate formulation review.
