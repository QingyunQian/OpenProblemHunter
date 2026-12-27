# PC-9865 · MA verification and completeness amplification from a smoothed Perron likelihood bound

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9865) · partial result

A StoqMA verifier admits an MA protocol if a nonnegative accepting eigenvector v has Bvₓ polynomially bounded off a sufficiently small exceptional set in the Born law, with B = Σₓvₓ. The theorem specifies the allowed tail mass in terms of the original gap. Conversely every MA language has a verifier of this form.

A branching test with one classical seed and a rounded spectral parameter gives amplification in the original reversible gate model. It permits nonnegligible original completeness error and needs no procedure to evaluate amplitudes, ratios or a guiding function.

The criterion can hold for unknown support and for sparse spikes. It is not automatic for nonnegative vectors, even for a biased product. General StoqMA versus MA remains unresolved.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Bravyi et al.](https://arxiv.org/abs/quant-ph/0611021), [Aharonov et al.](https://arxiv.org/abs/2010.02835), [Liu](https://arxiv.org/abs/2011.05733), [Bravyi on projection Monte Carlo](https://arxiv.org/abs/1402.2295).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
