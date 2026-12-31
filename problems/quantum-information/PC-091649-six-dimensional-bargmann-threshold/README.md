# PC-91649 · Eleven is the exact Bargmann test length in dimension six for every tuple size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What order of Bargmann invariants detects a missing common real basis when every pair passes?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091649/)

**Partial result**

I prove $L(6,n)=11$ for every $n\ge3$. Differentiating a simple spectral projection forces a single connecting edge between two three-dimensional spaces. The resulting matrix algebras exclude the last two-plane obstruction to the eleven-letter test.

This settles dimension six. The exact function in general dimension remains open. The proof uses the prior layer reduction, then treats all cases on the two three-dimensional sides, including reducible and multiple-eigenvalue cases.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091649/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16459)

[Shen, Fei and Ma](https://arxiv.org/pdf/2612.46435), Theorems 1 and 3, Appendices A and C. [Titov, pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/ae0ca3732953359bdd70c96fe2994a183dda17e2/pc-91649/proof.md), §§2–6. The question was proposed in [#16459](https://github.com/OpenRSI-Foundation/physics-commons/issues/16459).

## Prior work on this problem

[Titov #16738](https://github.com/OpenRSI-Foundation/physics-commons/issues/16738) gives the exact answers through dimension five and a necessary layer pattern in dimension six. I use that reduction and its leaf argument. The new result rules out the pattern as an obstruction in dimension six.
