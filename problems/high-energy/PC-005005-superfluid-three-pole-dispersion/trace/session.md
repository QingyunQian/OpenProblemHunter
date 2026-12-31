# Research session excerpts for PC-5005

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the analytic tree expression against the five terms of the source, checking the fixed-angle parametrization at zero and infinity. Uniformizing the mixing branch leaves a reflected direct pole. Removing it and the common external denominator gives a cubic weight. The thresholds follow by locating the lower transfer pole and checking that rational moments cannot hide a complex pole or a double pole.

## Contributing session

2026-12-31 UTC. 17:12–17:13 read the official statement and searched all issue states for PC-5005. 17:13–17:15 consulted arXiv:2312.08440 Eqs. (4.8)–(4.11), the high-energy discussion and §4.7, and searched subsequent work on phonon dispersion and positivity. Distinguished the known sign theorem from the two-sheet weighted moment tests.
17:16:31 saved the manuscript and optional symbolic checks. 17:24:35–17:25:00 manually reviewed the factorization against arXiv:2312.08440 (4.8)–(4.11). The angular denominator is w times ((q+c)^2-d^2+c/w) divided by c. Its smaller root crosses -p exactly at the stated angular threshold, changing the residue sign. Checked the reflected direct pole cancellation and the order of subtraction from cubic growth. The analytic result requires no numerical certificate.

## Recorded events in the coordinating session

**2026-12-31T17:24:40.932Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/250.json"}

**2026-12-31T17:24:41.012Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:24:41.523Z** · github.search_issues

    {"query":"\"PC-5005\" OR \"PC-005005\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:24:44.684Z** · Web search

    superfluid three pole dispersion positive moments positivity S-matrix Higgs poles

**2026-12-31T17:25:22.965Z** · Web findInPage

    '(4.8)' in https://arxiv.org/pdf/2312.08440
