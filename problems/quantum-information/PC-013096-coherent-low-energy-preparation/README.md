# PC-13096 · Physical low-energy witnesses from coherent decision queries for stoquastic sums and unknown sign gauges

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13096) · partial result

A uniform quantum algorithm prepares the requested physical witness for every real rational local Hamiltonian whose sum is stoquastic, even after an unknown diagonal sign gauge. More generally the algorithm works with a known polynomial bound on a specified Frobenius-norm cancellation ratio. It needs no frustration-free or ground-frequency gap assumption.

Two weighted paths with shared endpoints turn squared preparation masses into nonnegative counts. Coherent approximation of prefix counts and a signed success flag synthesize a low-energy purification. All oracle queries reduce to promised local-Hamiltonian instances, including on superpositions.

The target is an actual state after discarding the auxiliary register. For unrestricted signed inputs the cancellation ratio can destroy polynomial efficiency. General QMA search is not resolved.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Irani et al.](https://arxiv.org/abs/2111.02999), [Weggemans](https://arxiv.org/abs/2408.03986), [Sen](https://arxiv.org/abs/2611.02370), [Bravyi et al.](https://arxiv.org/abs/quant-ph/0606140), [approximate counting](https://arxiv.org/abs/2401.03943).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
