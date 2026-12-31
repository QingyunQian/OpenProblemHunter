# Research session excerpts for PC-91350

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The result combines previously established plane domination with a new exploration that keeps all connected sites at one fixed time even after ancestral deaths. The argument separates the capped trial law, the finite-scan collision bound and the independent transverse levels.

## Contributing session

UTC 2026-12-31. 17:08–17:09 checked both PC-91350 and PC-091350 in the all-state GitHub issue search. 17:16:17 read proposal #13177 and both prior submission summaries. 17:16:22 read Kuang #16110 at 4e5c12a94f0c829584b138f8b86a0a516e235179. 17:16:47–17:16:59 read the official PC-091350 page source and Cao #15965 at a27ea8e50a427bb55340ce93c794ecf97c5d1694, including the plane theorem and estimates in Sections 5–7. 17:17:20 searched for high-dimensional lattice threshold bounds and reviewed Fernley and Jacob arXiv:2609.09972. 17:17:36 rechecked GitHub across all states. 17:18:18 wrote the finite tree and rational scalar tests. 17:18:57–17:19:43 completed the marked-component proof and finite-depth exploration argument.
17:26 UTC. Replaced the optional numerical test in the proof with Taylor bounds. Manual review focuses on the distinction between the undirected discovery graph and oriented time-respecting transmission, the child-subtree count for surviving pairs, and the removal of explored vertices before each fresh query. No executable was used.

## Recorded events in the coordinating session

**2026-12-31T17:24:41.363Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4567.json"}

**2026-12-31T17:24:41.438Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:24:42.135Z** · github.search_issues

    {"query":"\"PC-91350\" OR \"PC-091350\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:24:47.036Z** · Web search

    high dimensional threshold all arrows family survival particle process coalescing walks

**2026-12-31T17:30:18.858Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16110}

**2026-12-31T17:30:19.452Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":15965}
