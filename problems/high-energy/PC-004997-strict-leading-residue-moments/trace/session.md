# Research session excerpts for PC-4997

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The research began with the known mass inequality and the distinction between mass and mass squared. I reviewed the positive-series continuation and the split at large spin per unit mass. The subleading logarithm, together with the positive definite Cauchy kernel, excludes a singular finite moment matrix at local equality. The resulting spin-six constraint remains conditional on that spectral boundary being realized.

## Contributing session

2026-12-31 UTC. 17:12–17:13 read the official PC-4997 problem and consulted the all-state GitHub issue search. 17:16–17:19 searched the linear-trajectory literature and consulted arXiv:2510.07991, arXiv:2412.17902, arXiv:2612.07430 and arXiv:2612.35453. Distinguished known mass concavity from a strict finite-block inequality for leading residues.
17:19:56 saved the manuscript and optional symbolic checks. 17:24:35–17:25:00 manually reviewed the large-spin expansion and forward normalization. The Gaussian fourth moment contributes 3/24. Integrating the transform once produces a logarithm with a negative coefficient after isolating the leading measure. Positive definiteness of the Cauchy matrix makes this logarithmic term decisive on any putative null vector. The spin-two null coefficient is -6. The analytic proof requires no finite search.

## Recorded events in the coordinating session

**2026-12-31T17:24:41.169Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/249.json"}

**2026-12-31T17:24:41.239Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:24:41.895Z** · github.search_issues

    {"query":"\"PC-4997\" OR \"PC-004997\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:24:44.269Z** · Web search

    angular locality Hankel positivity spin six massive string Regge bound null constraint
