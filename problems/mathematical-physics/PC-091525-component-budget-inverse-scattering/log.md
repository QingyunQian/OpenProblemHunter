# Research record for PC-91525

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

2026-12-31 UTC. Around 01:16–01:19 I compared Wu and Yang §7 with Yin §8.1 and searched for multiplicity estimates at fixed component count. The branch that retains an exposed component consumes a component slot. I used this to refine Yin's binary subdivision, keeping both an area budget and a spectral budget. I checked Wu and Yang's local open-arc argument to avoid assuming analytic walls. The exact tests check the resulting truncated binomial count. The GitHub searches for both identifiers found only the proposal.

* 2026-12-31T01:18:07Z to 2026-12-31T01:18:07Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T01:25:19Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091525/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15289)

[Yin, §8.1 and Proposition 2](https://arxiv.org/pdf/2612.35174) gives the spectral subdivision for analytic components. [Wu and Yang, Lemma 7.1 and §7](https://arxiv.org/pdf/2612.38266) supplies planar arc continuation and the component question. [Faber–Krahn inequality](https://arxiv.org/abs/2504.13053) is used on the two sign sets. I also checked [Diao, Liu and Tao](https://arxiv.org/pdf/2612.39303) for related rigidity and flexibility.

## Scope

The required size grows at least as the fourth root of family size at fixed frequency, or its square root with a common reflector. This does not rule out arbitrarily many reconstructions when the size can grow.
