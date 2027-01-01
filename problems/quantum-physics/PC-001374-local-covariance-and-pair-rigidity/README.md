# PC-1374 · Matched-pair rigidity for a large irreducible parent block

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[State-space criteria for exact quantum many-body scar realizability](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

**Partial result**

For long matched pairs of local dimension q and full Schmidt rank, a single nonflat Schmidt spectrum bounds the largest irreducible parent block fraction by 1−1/q, however small the splitting. The flat branch uses the component criterion of #6438. For arbitrary families the rank calculation only reformulates the algebra test.

The general test uses exponentially large state-independent multiplication tables. It characterizes the specified algebraic criterion. It does not infer thermalization of an individual Hamiltonian or efficient computation in the chain length.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

- [Qi and Ranard, local Hamiltonian reconstruction](https://arxiv.org/abs/1712.01850)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

- [Original scar question](https://arxiv.org/abs/2011.09486)
- [Commutant-algebra framework](https://arxiv.org/abs/2209.03377)
- [Earlier flat-pair theorem](https://github.com/fykuang02/PC-1374/tree/v1)
- [Submission and scope of #6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438)

## Prior work on this problem

Kuang [#6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438) proved the exact formula for flat separated pairs. I use that theorem only for the flat branch. The new structural obstruction concerns nonflat pairs. The general kernel construction uses the covariance method of Qi and Ranard.
