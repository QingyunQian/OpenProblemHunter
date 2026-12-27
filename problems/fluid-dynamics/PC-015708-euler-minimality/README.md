# PC-15708 · Branched and four-core minimal limits, and smooth steady limits that fail restricted minimality

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15708) · partial result

Every admissible degree-one plus degree-two vorticity is minimal. This admits both a branched steady limit and the four-core limits of a time-dependent rotating orbit. Conversely an explicit infinite family of smooth zonal steady limits fails the restricted test.

This resolves compatibility of both patterns and excludes universal restricted minimality. In the failure example a perturbed nonzonal streamline projection changes the field while both its generating Laplacian and its output belong to the specified constrained rearrangement closure.

These are actual Euler limits, including stationary and periodic examples. They do not imply generic creation of these patterns by mixing, or give the full classification for arbitrary initial fields.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Modin and Viviani](https://arxiv.org/pdf/2405.14282), [Dolce and Drivas](https://arxiv.org/abs/2204.03587), [Delgadino and Melzi](https://arxiv.org/abs/2509.16156). The related [#11050](https://github.com/OpenRSI-Foundation/physics-commons/issues/11050) uses the same degree-two energy deficit for instantaneous residuals, a different question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
