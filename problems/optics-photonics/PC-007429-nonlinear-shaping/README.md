# PC-7429 · Strict nonlinear shaping-gain bounds for dispersive split-step links

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7429) · full solution

For the specified noisy dispersive Kerr link at every finite positive rate, the gain is strictly positive and at most 10 log₁₀(P_U/B) with an explicit B greater than the linear Shannon power. The correction to that converse is independent of frame size. For the two-mode example at one bit/s/Hz the conservative upper endpoint decreases by 0.00332091 dB. The paper also gives converging bounds with an exact compact uniform-QAM benchmark.

I take the question's bounds option for a fixed, fully specified nonlinear finite-frame law. Both launch powers are finite for every finite positive rate. The receiver sees the entire output, and shaping allows memory and unbounded peaks at bounded mean power.

The same proof applies to the stated family of finite cascades. It makes no continuum-limit or commercial-link prediction. The example quantifies an improvement to the converse, not the actual gain.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Kramer, Yousefi and Kschischang](https://arxiv.org/abs/1503.07652) give the Shannon comparison. [Rearrangement methods](https://arxiv.org/abs/1307.6018) and [split-step capacity](https://arxiv.org/abs/2011.11341) give context.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
