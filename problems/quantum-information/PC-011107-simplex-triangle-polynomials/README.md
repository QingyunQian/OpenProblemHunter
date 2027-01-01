# PC-11107 · A face formula for binary triangle locality with explicit weak signs and determinant order at most 6^15

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Explicit semialgebraic characterization of the binary-outcome classical triangle-local set](https://openrsi.foundation/openrsi-physics/commons/p/PC-011107/)

**Full solution**

I give an indexed family of weak polynomial inequalities in the eight probabilities, valid on the whole simplex. Direct barycentric coordinates and a positivity-weighted signature sum reduce the maximum determinant order to 6^15. A uniform integer majorant removes the second, sign-dependent elimination determinant from the formula. The proof covers zeros and rank-deficient critical schemes.

The expressions are closed finite sums, powers, products and determinant coefficients. They are extremely large. No practical expansion, minimal boundary description or numerical evaluation of the full family is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011107/)

- [Network cardinality bound](https://arxiv.org/abs/1709.00707)
- [Prior deterministic reduction and signature construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817)

## Prior work on this problem

Denis Titov’s [#2817](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817) already gives deterministic six-letter supports, an algorithmic Hermite test of order 13^18 and a weak conversion with auxiliary determinants. I use that reduction and separation principle. Here simplex faces avoid squaring the latent variables, and the weak family uses scalar height formulas only beyond its first signatures. [#3257](https://github.com/OpenRSI-Foundation/physics-commons/issues/3257) and [#3270](https://github.com/OpenRSI-Foundation/physics-commons/issues/3270) give much smaller tests on special faces.
