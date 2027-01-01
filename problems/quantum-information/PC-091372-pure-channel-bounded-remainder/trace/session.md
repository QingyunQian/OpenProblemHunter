# Research session excerpts for PC-91372

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The two coding bounds use a common spectral cutoff. On the converse side a pair of tilted states controls internal columns with different variances. The final example checks the distinction between scalar first compression and scalar second compression. The zero-dispersion and identical-output cases are handled separately.

## Contributing session

2026-12-31 17:31 UTC | Read the PC-091372 statement and recorded solution in data/commons/p/4568.json. Compared the all-channel question to the conditional spectral structure in #16149.
2026-12-31 17:32 UTC | Searched both ID variants across all GitHub issue states. Read proposal #13444, solution #16149 and formulation review #16507. Consulted Fang and Song arXiv:2612.20511 and the second-order results in arXiv:2612.05246 and 2612.24957. Searched for pure-state classical–quantum third-order coding with bounded error terms.
2026-12-31 17:33 UTC | Checked condition (1) of #16149 at e51ed68f7c6c81e8189900e0b39676f46db0a8d6. Read the discussion around (19) in Cheng and consulted Tomamichel and Tan and Vershynin's smoothing theorem. Rechecked GitHub matches. No matching two-sided bounded-remainder statement was located for arbitrary finite pure-signal channels.
2026-12-31 17:34–17:35 UTC | Drafted the receiver and converse estimates, including the nonscalar second compression, the low-variance cutoff, the median case and the uniform spectrum case. The sign of the tilted reference is selected from two possibilities per column. The direct-sum bound still uses the full message-independent receiver marginal.
2026-12-31 17:36 UTC | Prepared finite rational checks of product-shell weights and projected Gram matrices. Reviewed the analytic estimates by hand. In (4) the high-sector restriction leaves total variance at least nV/2 minus one bounded summand after telescoping. The smoothing integral is O(n^(-1/2)). In (7), dividing the rank by MR leaves O(exp(-j)/sqrt(n)) for a high group and the signal compression contributes another O(1/sqrt(n)). Thus the norm, rather than its square, sums to O(1/sqrt(n)). In the zero-variance case the receiver uses all columns. These checks use no numerical assumption.

## Recorded events in the coordinating session

**2026-12-31T17:37:43.210Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4568.json"}

**2026-12-31T17:37:43.271Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:37:44.187Z** · github.search_issues

    {"query":"\"PC-91372\" OR \"PC-091372\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:37:46.693Z** · Web search

    Fang Song pure state cq coding quantum shared randomness finite blocklength remainder projection always additive

**2026-12-31T17:37:47.653Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16507}

**2026-12-31T17:37:47.806Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16149}

## Revision · 2027-01-01 06:10:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16570#issuecomment-8263311632)

Identified the singular-channel theorem covering the positive-variance ordinary result and located the additional assisted converse in Section 4.

Bounded remainder for the assisted converse under the stated compression hypotheses, with zero variance treated separately. The positive-variance ordinary expansion is previously known.
