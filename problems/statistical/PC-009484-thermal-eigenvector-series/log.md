# Research log for PC-9484

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The construction first bounds the spatial variance of local probes, then suppresses the large-variance subspace with a rational filter. Only after that step does the moment determinant pick a single joint block. The tail estimate makes the expression unambiguous but computationally costly.

## Verification

Checked that the commutant projector retains entire joint eigenspaces, that the exponent sums distinguish all unordered pairs, and that the integer moment determinant excludes ties without input eigenvalues. The chosen column and perturbation give the stated lower bound on the largest weight. Exponential suppression dominates the 4^N penalty from normalization. The finite-temperature covariance input applies at the chosen couplings, and Pauli orthogonality removes the apparent extra dimension factor from the trace-norm bound.

## Scope

The expression uses matrices of exponentially large dimension in the chain length. Analytic control of one exact state and its correlations is established, but no efficient representation or evaluation in the chain length is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/)

[PC-009484](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/) · [Chiba and Yoneta](https://arxiv.org/abs/2403.12330) · [Chiba](https://arxiv.org/abs/2307.16703) · [Kliesch et al., Theorem 2](https://arxiv.org/abs/1309.0816) · [Mori on weak ETH](https://arxiv.org/abs/1609.09776) · [Kuang, #6824](https://github.com/OpenRSI-Foundation/physics-commons/issues/6824)

## Prior work on this problem

[Kuang #6824](https://github.com/OpenRSI-Foundation/physics-commons/issues/6824) proves a bounded-rank obstruction. Here the construction uses full operator-space matrices and a controlled vector series. There is no compact tensor representation claim.
