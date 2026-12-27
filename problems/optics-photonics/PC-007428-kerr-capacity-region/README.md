# PC-7428 · Strong interference and exact rate regions in two specified Kerr multiplexing links

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7428) · full solution

I derive an exact single-letter two-user region for continuous biased intensity modulators with separate noisy coherent outputs, downstream dispersion and an exponential cross-phase law. Each axis reaches at least 3.596688 bits/use while the sum is at most 6.907518, leaving a strict tradeoff of more than 0.28585 bits/use. A second K-user link with arbitrary complex drives and fixed converted probe outputs gives an explicit capacity simplex.

The question allows the link and observations to be specified. Both constructions impose average power constraints and use independent messages and separate receivers. The first also has a hardware range constraint. In the second only the converted probe bands can be observed.

These are fixed synchronous coupled-mode models. They do not give a universal region for arbitrary dispersive fiber, unrestricted transmitters and unrestricted coherent receivers simultaneously.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Optical WDM bounds](https://arxiv.org/abs/2110.09405), [average power bounds](https://arxiv.org/abs/2610.19715), [Costa and El Gamal](https://isl.stanford.edu/groups/elgamal/abbas_publications/J022.pdf) and [Gaussian information derivatives](https://arxiv.org/abs/cs/0412108).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
