# PC-91640 · Reducing singular Rényi minima and adjoining arbitrary row and column multiplicities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can weakly entangling two locally optimal inputs reduce output Rényi entropy strictly above order one half?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/)

**Partial result**

For 1/2 < α < 1 the assertion is invariant under arbitrary full rectangular matrix amplification with a rank-one auxiliary input. It is also equivalent to the assertion on computable subspaces obtained by closing the zero-curvature directions under projected ternary products. A transverse growth estimate extends the criterion even to incomplete copy spaces. Both factors can have copies on both sides as well as singular, noncopy directions of zero curvature.

Soga [2] treated no common copy or a shared fixed side of support. Cao [3] treated a one-sided copy condition on every regular zero direction in one factor. Neither hypothesis holds for the pair in §5. The reduction uses the moving estimate of [2] and curvature comparisons of [1]. Earlier review #16454 discussed the formulation and prior work.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993)

[1] Yang and Gour, [The One Half Threshold for Local Additivity of Rényi Output Entropy](https://arxiv.org/pdf/2612.06433v1), especially Lemmas 6–7, the comparisons in (29) and (43), and §VI on singular inputs.

[2] Yohtaro Soga, [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [pinned materials](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), especially the moving-base lemma, the no-common-copy theorem and the example of §4.

[3] 曹皓玮, [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187), [pinned materials](https://github.com/gitchw/physics-commons-contributions/tree/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640), one-sided copy curvature condition and growth estimate.

[4] Xiaotian Li, [original proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993), and [formulation review #16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454).

## Prior work on this problem

[Soga #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) covers no common copy and provides a moving-base estimate. [Cao #16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) gives a one-sided curvature criterion. Here both sides can have copies alongside noncopy flat directions. [#16454](https://github.com/OpenRSI-Foundation/physics-commons/issues/16454) is my separate formulation review.
