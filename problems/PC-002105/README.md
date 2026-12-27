# PC-2105 · A positive root detects threshold collapse below the inverse square-root scale

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2105) · partial result

For the guaranteed primes, let $n=p+1$ and let $A_k$ be the T-basis minus-count distribution of the extended code state. Define $r$ by $\sum_{k\ge3} k A_k r^{k-2}=n A_0$. The threshold is $o(n^{-1/2})$ exactly when $r$ is, and then $\epsilon_{th}\sim 2r$. I also obtain an explicit lower bound in odds of $(2/27)^{n/6}/(n-1)^2$ and necessary coefficient inequalities on a whole linear range for a uniform subsequence.

The results give quantitative and asymptotic criteria in terms of the extended QR enumerator. The small-root test involves no cancellations and the first cubic obstruction uses only a pair of invariant coefficients.

The unconditional guarantee decays exponentially. I do not establish the existence of an infinite subsequence with a uniform floor or monotone thresholds.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Proof with a Python standard-library rational certificate. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Zurel, Jana and de Silva, High-threshold magic state distillation with quantum quadratic residue codes](https://arxiv.org/abs/2603.18560), especially the QR design, invariant expansion and Theorem 4.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
