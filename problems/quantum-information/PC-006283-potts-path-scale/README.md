# PC-6283 · Classical additive approximation for the physical integer Potts region at the AAEL scale

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6283) · partial result

For every fixed integer q ≥ 3 and arbitrary rational edge weights v_e ≥ −1 on a planar graph, I give a randomized classical additive estimator at the product of full elementary AAEL path norms, including the graph conversion factor. It works also at the grouped norm scale for logarithmic block width. Mixed attractive and repulsive edges are allowed.

This gives the classical side throughout the physical integer region at these scales. Passing from the path representation to a star graph preserves every block norm by a positive weighted closure trace and makes all local matrices entrywise nonnegative.

The algorithm takes time polynomial in q to the block width, the input length, the inverse accuracy and the log inverse failure probability. The superlogarithmic portion of the polylogarithmic grouping regime and the general complex-parameter dichotomy remain open. This is not a relative approximation.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Aharonov, Arad, Eban and Landau](https://arxiv.org/pdf/quant-ph/0702008) for path models and the original question and [Stahlke](https://arxiv.org/pdf/1305.2186) for nonnegative contraction sampling.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
