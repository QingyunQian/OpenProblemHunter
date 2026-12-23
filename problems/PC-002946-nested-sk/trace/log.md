# PC-2946 · Research log

Concise chronological summary of the original Codex run on 22 December 2026 (UTC). The full problem-scoped redacted session record (preserving all genuine tool requests, literature queries/opens, assistant progress updates, proof drafts, and git/issue outputs verbatim, with unrelated problems, provider-encrypted reasoning blobs, credentials, and private host/path details removed) is archived in [`session_trajectory_redacted.jsonl`](session_trajectory_redacted.jsonl).

## 02:54–02:57

Read PC-2946 in commons_founding.json. No exact PC-2946 problem key matched in commons_contributions.json. GitHub search with gh api on all issue states returned two hits, #4465 on PC-13741 and #4464 on PC-13735. Neither is a submission here.

Web queries included “Sherrington Kirkpatrick empirical metastate increasing system sizes uniform ground state Newman Stein convergence 2026” and “Sherrington Kirkpatrick ground state energy superconcentration polynomial zero temperature Hermite spectral sample”. Found arXiv:0907.3381 and arXiv:2609.09103. The latter abstract reports an upper variance exponent 7/15 at zero temperature.

First draft. Nesting reveals an induced subgraph, not a uniformly noised set of bonds. Weight an orthogonal expansion by its number of incident vertices. A small support of k vertices can carry at most k² distinguished edge derivatives of the ground energy. Resampling just the derivative edge costs little because the bond sign is a threshold. Predictability of the resulting sign from a smaller induced graph can then be bounded by the ground-energy variance. Reduce higher window moments to the second moment of a restricted overlap.

## 2026-12-22 02:59:51 UTC

Web open arXiv:2609.09103, equation (1.1), Theorem 1.3, equation (1.10). The upper bound is C N^(7/15) for the uncompleted off-diagonal maximum. The paper explicitly uses the interval-support result. Also opened arXiv:1407.4136 and 2108.11849.

Proof revision. Use the weighted Bessel bound with weight 1/v² on the full support of a ground-energy coefficient. This avoids choosing a hard support cutoff. If δ = 1−m/N, the new conditional norm costs at most C N^(−4/15)/δ. Use L¹ for the discarded one-coordinate part so its error costs N^(−1/2). Summing the 1/δ loss is harmonic.

## 2026-12-22 03:00:21 UTC

Final checks. For m=2 the binomial ratio is zero on all supports beyond 2, and for the distinguished edge the support size before removal is always at least 2. Constants in the conditional L¹ estimate use 4Φ(t)Φ(−t), not its square root. The final average variance is O(L^(−4/15) log L), summable on fifth powers, and their relative spacings vanish. This is an analytic argument.
