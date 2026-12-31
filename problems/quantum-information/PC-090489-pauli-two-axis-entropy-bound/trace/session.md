# Research session excerpts for PC-90489

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof builds on the dephasing integral and complementary hybrid in PC-8903. A concavity argument treats two incompatible axes and yields a converse for independent errors. Orthogonal branch registers extend it to mixtures. Comparing with the previous repetition-code lower bound identifies the order of the deficit on a family of paths in the full simplex.

## Contributing session

2026-12-31 UTC
17:58–17:59  Searched Physics Commons issues across states for PC-90489 and PC-090489. Read proposal #3647 and related work #4332, #5430, #13239. Consulted Ahmed et al., arXiv:2612.35474, on independent equal errors.
18:00–18:01  Read the official OpenRSI-Physics data/commons/p/4524.json and Yue Ma's proof linked from #13239 at commit 5b6c6d217daeae561f501599428e4ab59a59b1c2. Checked the connection with PC-8903 #16582 and the dephasing integral cited there from #39 and #1753.
18:01  Searched for upper bounds on Pauli quantum capacity near dephasing, and BB84 quadratic bounds at the antidegradable threshold. Selected the converse and dephasing deficit as the scope of a partial result.
18:01–18:03  Drafted version 1 of the two-axis contraction argument, flagged law extension, quartic expansion, and nondegenerate rare-error asymptotics.
18:03–18:04  Manually checked the complementary-register ordering in the telescoping sum, the equality of the two initial information budgets, both cases of (6), the sign of the quartic term and the residual Pauli law. Wrote a Python standard-library script for optional exact rational checks. No script execution or computational evidence is claimed in this draft.

## Recorded events in the coordinating session

**2026-12-31T17:59:56.978Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":3647}

**2026-12-31T17:59:57.048Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":4332}

**2026-12-31T18:01:11.590Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"3a4b2f847f33a9e47db851a3a5aba3ebf07d783e","path":"data/commons/p/4524.json"}

**2026-12-31T18:01:12.362Z** · github.search_issues

    {"query":"\"PC-90489\" OR \"PC-090489\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T18:01:19.180Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":5430}

**2026-12-31T18:01:19.240Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":13239}

**2026-12-31T18:01:22.794Z** · Web search

    Pauli channels near zero independent X Z BB84 quantum capacity upper bound dephrasure gap Gaussian channel 2026 2027 quadratic vanishing Pauli simplex

**2026-12-31T18:02:59.160Z** · Research file

    Read the first manuscript for review.
