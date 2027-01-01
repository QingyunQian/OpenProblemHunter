# PC-1374 · A two-interval scar criterion and a rigidity theorem for long partially entangled pairs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[State-space criteria for exact quantum many-body scar realizability](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

**Full solution**

Two-interval reductions suffice for a necessary and sufficient rank test for the large irreducible parent block, for arbitrary pure-state families. For long matched qudit pairs of full Schmidt rank the test reduces to a rigidity rule. Even one nonflat Schmidt spectrum forces the largest block fraction to stay at most 1−1/q, irrespective of how small the splitting is. The remaining flat case has a component criterion.

The general test uses exponentially large state-independent multiplication tables. It characterizes the specified algebraic criterion. It does not infer thermalization of an individual Hamiltonian or efficient computation in the chain length.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

- [Original scar question](https://arxiv.org/abs/2011.09486)
- [Commutant-algebra framework](https://arxiv.org/abs/2209.03377)
- [Earlier flat-pair theorem](https://github.com/fykuang02/PC-1374/tree/v1)
- [Submission and scope of #6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438)

## Prior work on this problem

Kuang [#6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438) proved the exact formula for flat separated pairs. I use that theorem only for the flat branch. The obstruction from a nonflat pair and the arbitrary-family correlation criterion below are separate results.
