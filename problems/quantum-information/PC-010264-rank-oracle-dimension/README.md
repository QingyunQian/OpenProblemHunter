# PC-10264 · A sharp dimension barrier for coherent rank tests of the trace

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10264) · partial result

Even for the promise tr(AB) in {1,2}, a coherent catalogue of affine rank tests has a sharp single-test threshold at dimension n²+1. At dimensions O(n) one can force at least Ω(n²) coherent calls on logarithmic-bit inputs. The lower bound extends to polynomial entries with a bounded joint multiplication budget and a deterministic read transcript.

This constrains rank-only implementations of the trace oracle in the Fourier proposal. The input ensembles are common to all addresses, so the bound allows superpositions and adaptive quantum queries.

The inputs are hidden after the initial classical reads. Unrestricted coherent QRAM preparation in the main question is open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Fine-grained quantum reductions](https://arxiv.org/abs/2509.19528) motivate the trace step. [Affine subspaces in determinantal complexity](https://arxiv.org/abs/2612.16495) give geometric context. See the source notes for the comparison.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
