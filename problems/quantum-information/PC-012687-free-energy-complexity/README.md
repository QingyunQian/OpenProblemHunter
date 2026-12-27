# PC-12687 · Stoquastic free energy is SBP-complete and a single thermal decision faces an oracle obstruction

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12687) · partial result

The low-free-energy promise problem lies in SBQP. Its real stoquastic restriction is SBP-complete even with β=1, a constant additive gap, two-body diagonal interactions and unit transverse field on every qubit, allowing repeated terms. In an entry-oracle model a public-coin task can use two parallel thermal decisions but no single promised decision, even with deterministic postprocessing and direct membership queries.

The path-sum normalization yields a second upper bound on the general problem. The intersection obstruction tests a possible route to qq-QAM many-one hardness. It treats both orientations of the returned bit.

The oracle upper construction uses entry circuits, which need not encode explicit local terms. The argument gives no unconditional separation and does not decide general qq-QAM hardness. The classification of the stoquastic subproblem uses polynomial multiplicities.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Free energy and qq-QAM](https://arxiv.org/abs/2510.06796), [Kretschmer, Theorem 12](https://arxiv.org/pdf/1902.02398), [stoquastic complexity](https://arxiv.org/abs/0806.1746), [quantum partition functions](https://arxiv.org/abs/2110.15466).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
