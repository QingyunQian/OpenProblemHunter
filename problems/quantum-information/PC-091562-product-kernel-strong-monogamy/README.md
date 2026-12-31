# PC-91562 · A product vector in a marginal kernel implies squared strong monogamy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the power 3/2 of the three-tangle give a valid strong monogamy inequality for every pure four-qubit state?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/)

**Partial result**

If any $\ker\rho_{Ai}$ contains a nonzero product vector, I prove $4\det\rho_A\ge\sum_i C_{Ai}^2+\sum_{i<j}R_{Aij}^2$. This implies the requested cubic inequality. The condition covers every state of Schmidt rank at most two across any balanced cut and a family of rank-three states. The proof evaluates two mixed three-qubit roofs exactly as ordinary two-qubit concurrences. A quantitative version also applies to full-rank balanced cuts.

The stronger squared inequality fails for some unrestricted states. The kernel condition is testable from one pair and requires no permutation symmetry. The full-rank criterion uses only pure-state polynomials and Euclidean norms. Neither condition is asserted to be necessary.

## Reproduction

Run python3 verify.py with the standard library. The script checks the discriminant against the full CKW quartic as formal polynomials, verifies its specialization, computes all balanced ranks by minors and checks both examples with exact rational arithmetic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15717)

[1] Wootters, [Entanglement of Formation of an Arbitrary State of Two Qubits](https://arxiv.org/pdf/quant-ph/9709029), Eqs. (7)–(10) and the ensemble minimization argument.

[2] Coffman, Kundu and Wootters, [Distributed Entanglement](https://arxiv.org/pdf/quant-ph/9907047), Eqs. (20)–(24).

[3] Regula et al., [Strong monogamy conjecture for multiqubit entanglement](https://arxiv.org/pdf/1405.3989), and Regula, Osterloh and Adesso, [Strong monogamy inequalities for four qubits](https://arxiv.org/pdf/1604.03419), including the failure of the unrestricted squared inequality.

[4] Dong et al., [Maximum residual strong monogamy inequality for multiqubit entanglement](https://arxiv.org/pdf/2602.10668), for the comparison with averaging and maximum bounds.
