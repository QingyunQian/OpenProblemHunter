# Research log for PC-11107

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I kept the deterministic reduction and sign-separation lemma of #2817. Direct simplex charts and the weighted sum permit smaller critical matrices. I bounded the separation constants by scalar expressions.

## Verification

Checked Laurent exponents, signature factors, minimal-face interior and all slack bounds, including identically vanishing coefficients and an empty sign product. All faces enter the common height constants.

## Scope

The expressions are closed finite sums, powers, products and determinant coefficients. They are extremely large. No practical expansion, minimal boundary description or numerical evaluation of the full family is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011107/)

- [Network cardinality bound](https://arxiv.org/abs/1709.00707)
- [Prior deterministic reduction and signature construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817)

## Prior work on this problem

Denis Titov’s [#2817](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817) already gives deterministic six-letter supports, an algorithmic Hermite test of order 13^18 and a weak conversion with auxiliary determinants. I use that reduction and separation principle. Here simplex faces avoid squaring the latent variables, and the weak family uses scalar height formulas only beyond its first signatures. [#3257](https://github.com/OpenRSI-Foundation/physics-commons/issues/3257) and [#3270](https://github.com/OpenRSI-Foundation/physics-commons/issues/3270) give much smaller tests on special faces.

## Revision · 2027-01-01 06:01:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17740#issuecomment-8273202311)

Credited Section 7 of #3257 explicitly and separated the determinant-order reduction from a description of the actual boundary.

Sharper determinant order for an unexpanded elimination procedure. Explicit geometric characterization of the binary triangle boundary remains open.
