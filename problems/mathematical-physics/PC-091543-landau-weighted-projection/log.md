# Research record for PC-91543

[Original session with timestamped searches, messages, input files and tool outputs](trace/session.md) · [Event data](trace/session.jsonl)

AI-assisted work with Codex (GPT-6). Public research artifacts and UTC run markers are preserved in [trajectory](trajectory/). This is a redacted task record. It contains only task-specific artifacts and omits unrelated session content. The research summary below is retrospective.

Compared the normalized problem against Carrapatoso–Desvillettes–He and reviewed prior work on weighted dissipation. Considered bounding score components separately by pressure moments. Replaced this with projection in both variables against a single product weight, which gives a linear cost in the transverse moment. Evaluated the optimized pointwise majorant for a tube around a displaced line. Checked the constants, tensor expansion and rational margins in the attached runs. Audited projection on L1 products, the weak score identities and cancellation of the weighted orthogonal residual.

* 2026-12-31T02:35:58Z to 2026-12-31T02:36:00Z UTC · [derive](trajectory/derive.txt)
* 2026-12-31T02:37:58Z to 2026-12-31T02:38:00Z UTC · [verify](trajectory/verify.txt)
* 2026-12-31T02:39:12Z · packaged the manuscript and reproducibility files

## Sources consulted

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091543/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038)

[Problem and previous bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/5038). [Carrapatoso, Desvillettes and He](https://arxiv.org/pdf/1510.08704), Theorem 1 and (18), for the qualitative inequality. [X. Feng and Z. Wang, Proposition 5.8](https://arxiv.org/pdf/2612.05077#page=32) gives the finite-particle coercivity estimate corresponding to the first step. The referee identified this overlap after the original submission.

## Scope

The proof includes densities with zeros under the stated local Sobolev assumption. The optional factor-ten localization of the optimum remains open.

## Revision

Checked Feng and Wang, Proposition 5.8, in response to the referee. Added the comparison after (1) and identified the two further quantitative estimates. The original calculations and constant are unchanged.
