# Research session excerpts for PC-7408

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The continuum construction gives stationarity and finite-volume mixing. A localized noise shift gives lower probabilities for prescribed peak patterns. Section 5 strengthens the original argument to densities in single long snapshots, arbitrary fixed prominence thresholds and a uniformly integrable tail, while keeping the order of the limits explicit.

## Contributing session

UTC 2026-12-31. 17:30:05–17:30:25 consulted the official soft-matter question via the OpenRSI-Physics site source, then searched PC-7408 and PC-007408 across all GitHub issue states. 17:30–17:31 read Chen #8392 and the current and wavelength discussion in Brauns and Marchetti, arXiv:2306.08868. 17:31:06–17:31:32 searched for conserved-current stochastic Cahn–Hilliard well-posedness, the coupling criterion for total variation and related work, and checked Kulik and Scheutzow's theorem and the model coefficients. 17:31:32 repeated the issue search. 17:32:24 drafted the negative-norm construction, testing the sign cancellation and the fourth-moment estimate. 17:33:13 completed the finite-time coupling and compact current-shift argument. Manual review covers the distinction between pointwise and distributional concentrations, the cost of the current primitive, exclusion of ties by occupation time, and the order of the long-time and large-box limits. No computations or simulations were used.

## Recorded events in the coordinating session

**2026-12-31T17:34:38.662Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/370.json"}

**2026-12-31T17:34:38.745Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:34:39.392Z** · github.search_issues

    {"query":"\"PC-7408\" OR \"PC-007408\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:34:44.751Z** · Web search

    noise nonreciprocal Cahn Hilliard SPDE wavelength peak distance stationary invariant measure

**2026-12-31T17:34:45.962Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":8392}
