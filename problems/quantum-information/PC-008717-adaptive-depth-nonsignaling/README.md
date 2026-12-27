# PC-8717 · A sharp depth hierarchy for modular targets with unlimited parallel nonsignaling resources

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8717) · partial result

Let d bound one party’s output alphabet per resource and let Q = lcm(1,…,d)ʳ. In r synchronized layers of arbitrary width the best worst-input TV error for the modular p box (with dummy parties) is 0 if p divides Q and exactly 1/(4Q) otherwise. The lower bound also holds for the n-way modular product target. One fixed finite resource per d attains the two-party rates for all p and r.

A circulation decomposition couples transcripts on a cycle of measurement contexts. The period need only increase by a common multiple once per layer, even with arbitrarily many independent boxes and real-valued probabilities. Any candidate for universality therefore needs unbounded synchronized depth or more general orderings.

The sharp upper construction concerns a two-party marginal target, with other terminals inert. The lower bound allows full-arity resources. The main question permits growing depth and general local orderings and remains open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Dupuis et al.](https://arxiv.org/abs/quant-ph/0701142), [Forster and Wolf](https://arxiv.org/abs/0808.0651), [finite versus finite-expected simulation and modular conversions](https://conjectures.nist.al/results/nonlocality-finiteness-dichotomy/), [arity-restricted networks](https://arxiv.org/abs/2606.08488).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
