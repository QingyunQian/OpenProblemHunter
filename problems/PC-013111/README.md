# PC-13111 · Polynomial sampling at depth three and 20 percent depolarization on arbitrary matchings

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13111) · partial result

For any three matchings, independent Haar first-layer gates and arbitrary later gates, the noisy output can be sampled in polynomial time on a $1-\delta$ fraction of circuits at depolarizing replacement rate $p\ge1/5$. Runtime is polynomial in size and both inverse tolerances. A 4,096-interval rational bound proves subcriticality of a two-color cluster process.

This excludes a region of the shallow regime even with nonlocal wiring. The independent random first layer permits a Schmidt-dependent ensemble of product inputs and surviving entangled pairs. Measure-and-prepare flags dilute the last edges separately.

I do not exclude hardness at weaker noise or other depths. The 20 percent value is a sufficient bound. Conditioning on the sampled classical records is part of the sampler.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic simulation theorem with an exact Python certificate. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

The all-state search also returned [proposal #4153](https://github.com/OpenRSI-Foundation/physics-commons/issues/4153) about ideal square-grid hardness. I found no earlier solution for this three-layer noisy regime.

[Induced Haar measures](https://arxiv.org/abs/quant-ph/0012101), [monitored unraveling](https://arxiv.org/abs/2306.16455), [geometric noisy sampling](https://arxiv.org/abs/2610.00548).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
