# PC-9656 · A classical unbalanced homodyne sampler for bounded occupied-mode cut ranks

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9656) · partial result

Given a binary tree of occupied modes with real cross ranks at most w in the occupied principal block of Σ, I obtain a classical sampler of complexity (m+1)^O(w+1) times a polynomial in the input length, M, 1/ε and log(1/η) at bin-law TV error ε. This allows linear photon count, dense support, full global rank and arbitrary real output mixing with fixed-field encodings.

The Gaussian sufficient statistic removes the real output rotation. All scalar-prefix densities reduce to conditional moments on the same tree, and an integrated dyadic coupling controls exponentially fine final bins.

The tree is supplied. The claim assumes fixed squeezings and the stated arithmetic encoding. Circuits of unbounded cut rank remain open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Original model](https://arxiv.org/abs/1707.09245), [non-Gaussian simulation](https://arxiv.org/abs/2404.07115), [limited connectivity](https://www.nature.com/articles/s41598-024-58136-1).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
