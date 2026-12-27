# PC-5552 · An 18-by-10 one-PR inequality rules out simulation through θ = arccos(223/500)/2

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5552) · partial result

A single PR box with arbitrary shared randomness cannot simulate all projective measurements of the pure two-qubit state for any 0 < θ ≤ arccos(223/500)/2 (about 0.554 radians). The one-box bound is exactly 50. The quantum excess is at least 9(1−cos 2θ)·353/10⁶.

This expands the excluded interval beyond the earlier four-by-three numerical crossing around π/7.8. The Bell expression uses a nine-cycle and one pole, with the Alice measurements aligned to the conditional Bloch vectors.

This excludes a full continuous interval, with the product endpoint omitted. Angles between the new endpoint and π/4 remain undecided by the test.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Brunner, Gisin and Scarani, Eq. (14)](https://arxiv.org/pdf/quant-ph/0412109#page=5), [Tang, Wang and Bai on multi-box upper bounds](https://arxiv.org/abs/2610.32319).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
