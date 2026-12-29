# PC-91343 · The physical finite-string correction from the left derivative of the leading cost

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091343/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

For every fixed λ > 0 the revised limit exists and is C′₋(λ) [log(b C′₋(λ)/(32 a C(λ))) − 1], where C is the leading variational cost, C′₋ its positive finite left derivative and b the terminal constant of Zhang and Cui. The proof allows arbitrary wiring, imposes exact current matching and restores integer counts. It does not require a unique leading minimizer.

## Reproduction

Run `python3 -IB verify.py` with Python 3.11 or later. This uses only the standard library at 80 decimal digits. Compare with `check.txt`. The two splice examples check the terminal equation, convex minimum under perturbations, and limiting coefficients of both signs. The model check uses the 4096-term partial sum for b/a in both expressions. These finite checks take log N = λ 2^m and omit the exponentially small rounding term, retained in the proof.

## Sources and scope

[Problem and revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/11405), [reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/11405#issuecomment-8163296154), [Zhang and Cui, base analysis](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/proof.md), [correction note, Theorem 1 and Propositions 2–3](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/correction.md).

Claimed full answer for the stipulated model at each fixed positive λ. The left derivative is equivalently an extremum over leading partitions, specified in Sections 2–3 of the proof. No claim of a closed elementary form for C, differentiability on both sides or uniformity as λ approaches zero.

Text and original data CC BY 4.0. Code Apache-2.0.
