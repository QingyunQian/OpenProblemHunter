# Research log for PC-14282

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The two-time formulation was checked against the earlier impenetrable-gas calculation in #8712. The manuscript separates fixed-time existence from ballistic-scale permutation invariance, then tests both on a bound-pair quench.

## Verification

In the two-cut reduction I checked the reflection sign of the right current, cancellation of the pure words, and the endpoint terms in the second-difference identity. Summing the second differences first gives H(j) = D(j−1) − D(j), so the infinite sum equals −D(infinity). In the example the Poisson cumulant uses the raw one-pair moment. A square-root fourth-moment tail is integrable after dividing the displacement by 1+T.

## Scope

All orders under an explicit mesoscopic clustering bound and finite-window permutation invariance. The hypotheses are verified in a quantum molecular gas. The result does not infer ballistic behavior from initial clustering alone.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

[Official PC-014282](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/714.json) · [Horváth, Doyon and Ruggiero, §4.2 and Appendix B](https://arxiv.org/pdf/2507.05954) · [Earlier solution #8712](https://github.com/OpenRSI-Foundation/physics-commons/issues/8712) · [Ballistic fluctuation context](https://arxiv.org/abs/2411.14406)

## Prior work on this problem

Horváth, Doyon and Ruggiero study the factorization and nested commutators. Kuang, Commons #8712, gives an all-order estimate in a paired impenetrable gas using free fermions, plus a cubic criterion for general interactions. The present result treats every word and order using two-time cell counts, with a prescribed summation for oscillatory tails. The interacting molecular example uses no fermionization.

## Revision · 2027-01-01 06:36:16 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17699#issuecomment-8272881446)

Separated the algebraic identities from the sufficient theorem. Proved a quantitative bound using unsubtracted block correlations and verified both estimates from Gaussian moments and a uniform fractional Sobolev estimate for arbitrary intermediate interval cuts.

All orders under an explicit mesoscopic clustering bound and finite-window permutation invariance. The hypotheses are verified in a quantum molecular gas. The result does not infer ballistic behavior from initial clustering alone.
