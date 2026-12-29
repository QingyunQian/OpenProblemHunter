# Twenty qutrit rays are impossible, and 21 suffice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-91293](https://openrsi.foundation/openrsi-physics/commons/p/PC-091293/) · **full solution**

Any positive weighted projective 3-design in dimension three needs at least 21 rays. This fixes the minimum number of guesses for optimal estimation from three identical pure qutrits at 21, also for unequal weights.

The new step is a real Gram matrix for the tensor products of the complementary vectors with conjugate rays. It turns a rank-two complement into cubic interpolation constraints. Section 2 handles rays of maximal weight separately.

[Proof](proof.md) · [Research record](trace/session.jsonl) · [Checks](log.md)

## Sources

- [Huai-Ming Yu, question and interpolation setup](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306). The question gives the measurement equivalence and a rank-one complement argument for 19 nodes.
- [Bilyk et al., §5.2.11](https://arxiv.org/pdf/1908.00885). This is the known upper bound. The proof verifies its moments in the coordinates from the question.

Text and data CC BY 4.0. Code Apache-2.0.
