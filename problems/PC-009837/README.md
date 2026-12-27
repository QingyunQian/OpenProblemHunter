# PC-9837 · Certifiable one-clean-qubit sampling with random addresses and a direct-product hardness bound

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9837) · full solution

A mixed register selects one of K independent bounded-gap decisions. Every output probability lies between 1/(4K) and 3/(4K). Classical identity testing needs O(K/ε²) samples. Under constant-error average-case hardness of single-run DQC1 decisions no efficient classical sampler gets TV 0.001 on 90% of these efficiently drawn circuits at all large sizes.

Conditional existence in the permitted non-universal setting. A second result uses only a worst-case circuit lower bound, allowing a nonuniform distribution, and excludes even inverse-polynomial sampler success on the hard lengths.

The assumptions and length quantifiers are explicit. This is structured mixed-state sampling, with an unbounded classical tester. No hardness transfer to Haar or IQP circuits is claimed.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Knill and Laflamme](https://arxiv.org/abs/quant-ph/9802037), [review of computational advantage in quantum random sampling](https://arxiv.org/abs/2206.04079).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
