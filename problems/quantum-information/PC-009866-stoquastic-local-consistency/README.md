# PC-9866 · Many-one StoqMA hardness at locality five and completeness with one unsaturated coherence

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9866) · partial result

Stoquastic Local Consistency is StoqMA-hard under deterministic many-one reductions already for five-local nonnegative rational targets with at most one positive off-diagonal pair strictly below its PSD ceiling. The restriction with at most one such pair in the whole list is in StoqMA, hence complete at locality five.

The general hardness direction is strengthened from Turing to many-one. Parity wires hide unknown logical diagonals in every propagation marginal. For membership in the restricted case, squared frequency penalties and saturated two-by-two blocks leave only one linear objective. General consistency is also many-one equivalent to simultaneous StoqMA tests on one common witness.

Membership with arbitrarily many unsaturated positive coherences remains open. A surplus in one linear objective can mask another deficit. No general StoqMA amplification theorem is assumed.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Liu](https://arxiv.org/abs/0712.1388), [Bravyi et al.](https://arxiv.org/abs/quant-ph/0611021), [Broadbent and Grilo](https://arxiv.org/abs/1911.07782), [Grilo and Rozos](https://arxiv.org/abs/2605.02845).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
