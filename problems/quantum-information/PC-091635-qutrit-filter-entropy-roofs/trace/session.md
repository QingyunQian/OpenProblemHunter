# Research session excerpts for PC-91635

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof first expresses the output coherence requirements in the blocks of the dual channel. It then preserves intensity ratios in a rank-reducing pure decomposition. The block entropy inequalities yield both marginal convex-roof terms. The examples test the criteria outside the older covariance assumptions.

## Contributing session

2026-12-31 17:31 UTC | Consulted PC-091635 and its recorded result #16183 in data/commons/p/4581.json.
2026-12-31 17:36 UTC | Checked both ID variants across all GitHub issue states. Read proposal #15985, solution #16183 with fixed proof 9e00a7ba106bf27b21d29602842ca84044f6ad9f and the formulation review #16453.
2026-12-31 17:37 UTC | Examined Zhen and Wang arXiv:2612.35180, Wu arXiv:2610.40585 Theorem 3.1, Adesso and Fang arXiv:2612.26557 and searches for Schur filters, support graphs and rank-one preparation terms. Compared the phase-covariant forms with general preparation effects.
2026-12-31 17:38 UTC | Checked the dual Choi extraction in Wu §5 and rechecked GitHub issues. Established the two-ratio pure decomposition criterion and its extension to a polynomially compatible triangle. No matching argument for these general effects was found in the records searched.
2026-12-31 17:38–17:40 UTC | Wrote the convex-closure bound and its complementary-channel consequence. Added two examples with noncommuting preparation effects, strictly positive Choi matrices and distinct eigenvalues of the output on the identity.
2026-12-31 17:40 UTC | Prepared rational supplementary checks and reviewed the proof by hand. At rank s at least two, the real supported Hermitian dimension s^2 strictly exceeds the three constraints including trace. In the triangle case differentiating the product identity at the original matrix uses only positive reference entries, so the resulting linear dependence remains valid on singular components. For the examples the partial-transpose expectations simplify to -7/12 and -5/9. Positive definiteness of all three noise effects gives rank nine without numerical eigenvalue tests.

## Recorded events in the coordinating session

**2026-12-31T17:15:01.284Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4581.json"}

**2026-12-31T17:41:22.776Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:41:23.911Z** · github.search_issues

    {"query":"\"PC-91635\" OR \"PC-091635\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:41:31.153Z** · Web search

    strong superadditivity convex roof qudit qutrit channels Wu Zhen Wang additivity Holevo operators 2026

**2026-12-31T17:41:40.205Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16183}

**2026-12-31T17:41:40.351Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16453}
