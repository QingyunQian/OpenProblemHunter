# Research log for PC-1374

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I separated the general input-data question from an explicit family where rank computation is unnecessary. Checking the two lifts in Schmidt coordinates produced an additive conserved observable. The flat branch was compared with the existing component theorem.

## Verification

The real covariance kernel captures Hermitian parents, after which complex spans are appropriate. Centered strings on distinct pair sets have orthogonal images. Two possible lifts must be complementary. Holding all but one nonflat site fixed yields the stronger fraction bound 1−1/q. The last product criterion explicitly uses #6438.

## Scope

The general test uses exponentially large state-independent multiplication tables. It characterizes the specified algebraic criterion. It does not infer thermalization of an individual Hamiltonian or efficient computation in the chain length.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

- [Original scar question](https://arxiv.org/abs/2011.09486)
- [Commutant-algebra framework](https://arxiv.org/abs/2209.03377)
- [Earlier flat-pair theorem](https://github.com/fykuang02/PC-1374/tree/v1)
- [Submission and scope of #6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438)

## Prior work on this problem

Kuang [#6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438) proved the exact formula for flat separated pairs. I use that theorem only for the flat branch. The obstruction from a nonflat pair and the arbitrary-family correlation criterion below are separate results.

## Revision · 2027-01-01 06:01:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17729#issuecomment-8273048184)

Made the nonflat matched-pair obstruction the principal result, cited covariance reconstruction and identified what equation (1) still requires.

Rigidity for separated matched pairs with full Schmidt rank. Classification for general families without generating the parent algebra remains open.
