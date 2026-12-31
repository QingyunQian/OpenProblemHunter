# Research session excerpts for PC-91578

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The previous certificate is used at its original bins. A spatial constraint on active centers and a two-sided projection restriction reduce the per-leaf rate. The comparison makes explicit which numerical inequalities come from the fixed earlier proof and which follow by elementary Taylor and Gaussian tail bounds.

## Contributing session

UTC 2026-12-31. 17:08–17:09 reviewed the official question in the previous free list and proposal #15747, searched both PC-91578 and PC-091578 over all issue states, and read Cao #16025 at 81a06fc17bea9f214700e82649214a064137c42c. 17:09:16 searched for high-dimensional Poisson void bounds and found Charbonneau and Michelen, arXiv:2611.07196. 17:10:11 read Cao's published numerical check. 17:10:29 read the official PC-091578 site source on GitHub. 17:11:20 wrote the rational rate verifier. 17:12:56 wrote the first manuscript for the active-center and projection refinements.
17:27:05–17:28:05 UTC. Re-read the published output check_output.txt at Cao's pinned commit. Replaced the new numerical enumeration with a hand comparison at the exact 100 bins of the prior proof. Manual review covers the sign flips restricted to the projected normals, the same cut fraction in both Poisson factors, the stationary-function derivative comparison and the mandatory parent term at the two lowest levels. The earlier paper's computer-assisted bounds are explicit inputs. The suggested finer-grid verifier has not been run.

## Recorded events in the coordinating session

**2026-12-31T17:15:01.426Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4578.json"}

**2026-12-31T17:15:01.486Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:15:02.456Z** · github.search_issues

    {"query":"\"PC-91578\" OR \"PC-091578\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:15:06.082Z** · Web search

    Poisson Lorentz gas critical density high dimension upper logarithmic Voronoi vacant

**2026-12-31T17:30:19.315Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16025}
