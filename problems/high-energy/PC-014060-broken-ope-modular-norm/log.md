# Research log for PC-14060

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument tests the state on a larger ball and evaluates the ordinary OPE on a smaller one. The primary-only bound controls absolute summability, while the full descendant expansion and continuity in the larger norm establish the equality.

## Verification

The type-I norm uses the quarter powers on both sides and its dual uses the opposite powers. Multiplying the scalar insertion by R to its dimension normalizes it against the radial conjugate. The full radial tail contracts by (S/R)^D before applying the broken-state functional. Truncation precedes the large-charge limit. The indispensable domain and boundedness assumptions remain explicit.

## Scope

Local normality and finite stress normalization do not by this argument imply finite sandwiched order-two divergence. I do not prove that extra hypothesis for general interacting moduli vacua, or use divergence of the norm as a counterexample.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/)

- [Official PC-014060 record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/703.json), [moduli-space example](https://arxiv.org/abs/2406.02679), [Coulomb branch, Sec. 7](https://arxiv.org/abs/2405.19043).
- [Vacuum OPE convergence](https://arxiv.org/abs/1208.6449), [ball modular geometry](https://arxiv.org/abs/1102.0440), [sandwiched Rényi divergences in local QFT](https://arxiv.org/abs/2605.15272).

## Prior work on this problem

Perturbative examples and planar Coulomb-branch calculations establish particular checks. The modular geometry, ordinary vacuum OPE theorem and order-two duality are established separately. I connect them to control both absolute convergence and identification with the broken-state answer, with an explicit error for the limit of preparations. I found no earlier PC-14060 issue solution.

## Revision · 2027-01-01 06:17:26 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17684#issuecomment-8272521104)

Attributed all-distance convergence and the free scalar test, proved the equivalence on the word span, and distinguished the full-algebra requirement.

Local modular formulation and quantitative bounds for preparation limits under the required domain and dual-norm assumptions.
