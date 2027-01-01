# Research log for PC-91372

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The two coding bounds use a common spectral cutoff. On the converse side a pair of tilted states controls internal columns with different variances. The final example checks the distinction between scalar first compression and scalar second compression. The zero-dispersion and identical-output cases are handled separately.

## Verification

For superpositions the diagonal upper bound on the tensor product of squared norms controls all off-diagonal terms after the telescoping expansion. Achievability uses only the off-block squared Gram norms after internal diagonalization. In the converse the rank bound and the compressed probability bound each supply a factor n^{−1/2} in the squared error norm. The fixed receiver marginal removes the dimension of the entangled resource from that estimate. The zero-variance case has a separate dimension argument.

## Scope

Earlier solution #16149 treats output sectors with two scalar Choi partial traces, including discrete memoryless channels. Two distinct nonorthogonal pure output signals already escape that class. This proof uses a spectral cutoff, two tilted output states and separate control of spectral intervals under the tilted states and under the signals. #16507 concerns the problem formulation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444)

[1] [Proposal #13444](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444), [formulation review #16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) and 曹皓玮, [#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149), [fixed proof §1, condition (1)](https://github.com/gitchw/physics-commons-contributions/blob/e51ed68f7c6c81e8189900e0b39676f46db0a8d6/pc91372/proof.md).

[2] Fang and Song, [Second-order entanglement-assisted classical capacity](https://arxiv.org/pdf/2612.20511), and [Second-order duality of entanglement-assisted quantum channel coding and simulation](https://arxiv.org/abs/2612.24957), for context on the Gaussian order. No general third-order assumption is used.

[3] Tomamichel and Tan, [Second-Order Asymptotics for the Classical Capacity of Image-Additive Quantum Channels](https://arxiv.org/abs/1308.6503), and Cheng, [Simple and Tighter Derivation of Achievability for Classical Communication Over Quantum Channels](https://journals.aps.org/prxquantum/abstract/10.1103/PRXQuantum.4.040330), especially Remark 5 and the discussion near (19), for the unassisted context.

[4] Vershynin, [A friendly proof of the Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf), Theorems 0.1 and 3.3, for the scalar normal approximation and Esseen smoothing.

## Prior work on this problem

[#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149) gives a bounded-remainder expansion under sector conditions on Choi projections. The theorem here includes arbitrary pure-state signals, even nonorthogonal ones outside those conditions, and a mixed class. [#16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) is my separate review of the question.

## Revision · 2027-01-01 06:10:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16570#issuecomment-8263311632)

Identified the singular-channel theorem covering the positive-variance ordinary result and located the additional assisted converse in Section 4.

Bounded remainder for the assisted converse under the stated compression hypotheses, with zero variance treated separately. The positive-variance ordinary expansion is previously known.
