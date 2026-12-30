# PC-14738 · Kinematics and background ambiguity of flare ribbon slip

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014738/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14145#issuecomment-8209743616) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6cbf68a416c9c9983575ee6265e7c8985c411797/problems/plasma/PC-014738-ribbon-motion-decomposition)

**Partial result.** At a regular ribbon footpoint the fixed-label contribution of a localized coronal voltage is its signed cross-ribbon gradient divided by normal field. A moving center and an illuminated kernel involve additional label selection. Exact magnetic examples show different center and fixed-label speeds and a reversal of the large-scale drift. Without a constrained background even the local sign can change.

A kinematic diagnostic with constructed fields. There is no data-derived background or application to a tearing simulation.

Previous work tracked spiral footprints and reported UV speeds and intervals. This gives a label-resolved velocity and voltage decomposition, a flux-weighted compensation test and explicit examples where center drift misrepresents the sign or size of slip. A compactly supported area-preserving variation now demonstrates nonuniqueness even with exterior agreement.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and SciPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014738/)

[Wyper and Pontin, localized twist](https://arxiv.org/abs/2108.10966), [Chouliaras et al., tracking magnetic spirals](https://arxiv.org/abs/2606.13291), [Li et al., 31-flare IRIS sample](https://arxiv.org/abs/2606.27641), [Chen et al., light-bridge ribbon](https://arxiv.org/abs/2603.22940).

Text and data CC BY 4.0. Code Apache-2.0.
