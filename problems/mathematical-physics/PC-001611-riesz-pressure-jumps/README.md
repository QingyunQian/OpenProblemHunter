# PC-1611 · Semiconvexity in every dimension and the exact singular set of one-dimensional Riesz optimizers

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1611) · partial result

Every fixed-N optimizer and its pressure are globally semiconvex and Lipschitz, with density vanishing at least to order d/s at zeros. In one dimension the positivity set is a single interval. Both endpoints have exact order 1/s, and the only interior failures of C¹ are strictly positive derivative jumps at the N−1 integer-mass quantiles. The jump sizes are explicit.

This addresses sharp regularity and the geometry of support. In particular, interior C¹ regularity fails for every one-dimensional optimizer.

Uniqueness and radial symmetry of the optimizing density and the higher-dimensional support and plan classifications remain open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Rosenzweig](https://arxiv.org/abs/2608.17155), [Di Marino and Lelotte](https://arxiv.org/abs/2607.11440), and [Colombo, De Pascale and Di Marino](https://cvgmt.sns.it/media/doc/paper/2200/ColDepMarNET.pdf) on one-dimensional transport.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
