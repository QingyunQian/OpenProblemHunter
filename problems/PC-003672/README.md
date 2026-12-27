# PC-3672 · Parallel product surgery can lose an unbounded factor of protected distance

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3672) · negative result

No. I construct regular cyclic-support binomial seeds with d = r²+r−1 and a weight-two attachment measuring three disjoint logical ZZ pairs for which the protected merged distance is at most 8r−2, for every integer r ≥ 7. A [[54018,18,55]] example has an undetected weight-54 error anticommuting with a surviving data-only logical X.

This disproves the unrestricted distance-preservation statement. The two-step cyclic graphs have a quadratic shortest odd-parity walk, but a rectangular auxiliary stabilizer can cancel the boundary of two much shorter open walks on the data. The seeds have one nonzero per row and column and decompose into sectors, as permitted by the definition.

The upper bounds on merged distance need not be tight. The conditional weak-expansion theorem and the published finite instances remain intact. A requirement of connected seed support would change the problem.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof plus two runs of a Python 3 standard-library lift and shortest-walk test. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Challenge #7687](https://github.com/OpenRSI-Foundation/physics-commons/issues/7687) discusses the v2 hypotheses. I checked the updated statement and found no earlier solution under either ID in the accepted list or all-state search. The construction uses the shared gcd condition and the auxiliary gauge definition.

[QGPU v2, Definition 1, Theorem 16 and Appendix E](https://arxiv.org/pdf/2603.05398) and [statement history #7687](https://github.com/OpenRSI-Foundation/physics-commons/issues/7687).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
