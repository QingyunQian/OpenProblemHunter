# Research record for PC-5749

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record, not a complete session export. The research summary below is retrospective.

Searches used Bs K LHCb correlations, two bins and low versus high Vub/Vcb. The first exploratory fit treated the reported integrated errors as SDs and checked correlation sensitivity. The joint posterior was described as non-Gaussian, and a supplement request was rate-limited. I switched the primary analysis to the full printed FLAG parameter covariance. The shape script then tested exact central interpolation. The verification adds a quadrature cross-check and fits allowing data errors. The first script is retained for provenance, not for interpreting its chi-square tails.

* 2026-12-30T16:55:40Z to 2026-12-30T16:55:41Z UTC · [trial](trajectory/trial.txt)
* 2026-12-30T17:01:28Z to 2026-12-30T17:01:30Z UTC · [shape](trajectory/shape.txt)
* 2026-12-30T17:02:07Z to 2026-12-30T17:02:10Z UTC · [verify](trajectory/verify.txt)
* 2026-12-30T17:04:00Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

[LHCb](https://arxiv.org/pdf/2012.05143), [HFLAV](https://arxiv.org/pdf/2411.18639), [FLAG](https://arxiv.org/pdf/2411.04268), [joint analysis, updated bin inputs and normalization](https://arxiv.org/pdf/2308.04347).

## Scope

The primary test uses the enlarged FLAG covariance and tree-level SM rates. I also give a sensitivity test for a combined sum-rule and lattice input. The fits do not establish which extrapolation is correct or reconstruct an unpublished experimental likelihood.
