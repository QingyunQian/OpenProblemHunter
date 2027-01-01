# PC-91372 · A bounded coding remainder for all finite pure-state classical–quantum channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does entanglement-assisted classical communication always have a well-defined logarithmic correction?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/)

**Partial result**

For the specified class the assisted logarithmic message count has the same bounded-remainder expansion as the ordinary one. Theorem 2.11(a) of Baghali Khanian, Hayashi, Leung, Salek and Smith already gives the unassisted positive-variance result. The new converse controls codes with unrestricted prior entanglement. For all channels in this class the entanglement-assisted and unassisted logarithmic message counts both equal n(S(σ)−ln r) + √(n V(σ)) Φ⁻¹(ε) + O(1). Here σ is the entropy-maximizing average output, r the common output rank and V the entropy variance. Both the cube-root and logarithmic terms vanish. The result includes arbitrary finite families of noncommuting pure signals, with no symmetry condition, and holds even at ε = 1/2.

Earlier solution #16149 treats output sectors with two scalar Choi partial traces, including discrete memoryless channels. Two distinct nonorthogonal pure output signals already escape that class. This proof uses a spectral cutoff, two tilted output states and separate control of spectral intervals under the tilted states and under the signals. #16507 concerns the problem formulation.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

- [Baghali Khanian, Hayashi, Leung, Salek and Smith, arXiv:2612.47863v1, Theorem 2.11(a)](https://arxiv.org/abs/2612.47863v1)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444)

[1] [Proposal #13444](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444), [formulation review #16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) and 曹皓玮, [#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149), [fixed proof §1, condition (1)](https://github.com/gitchw/physics-commons-contributions/blob/e51ed68f7c6c81e8189900e0b39676f46db0a8d6/pc91372/proof.md).

[2] Fang and Song, [Second-order entanglement-assisted classical capacity](https://arxiv.org/pdf/2612.20511), and [Second-order duality of entanglement-assisted quantum channel coding and simulation](https://arxiv.org/abs/2612.24957), for context on the Gaussian order. No general third-order assumption is used.

[3] Tomamichel and Tan, [Second-Order Asymptotics for the Classical Capacity of Image-Additive Quantum Channels](https://arxiv.org/abs/1308.6503), and Cheng, [Simple and Tighter Derivation of Achievability for Classical Communication Over Quantum Channels](https://journals.aps.org/prxquantum/abstract/10.1103/PRXQuantum.4.040330), especially Remark 5 and the discussion near (19), for the unassisted context.

[4] Vershynin, [A friendly proof of the Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf), Theorems 0.1 and 3.3, for the scalar normal approximation and Esseen smoothing.

## Prior work on this problem

[#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149) gives a bounded-remainder expansion under sector conditions on Choi projections. The theorem here includes arbitrary pure-state signals, even nonorthogonal ones outside those conditions, and a mixed class. [#16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) is my separate review of the question.
