# PC-6940 · The sharp full-Schmidt-number Pauli cutoff for every n

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · partial result

For k = 2ⁿ−1 and every n ≥ 2 the unrestricted Schmidt-number witness maximum is exactly 1+2μ(n,k). The proof extends the known cutoff through all n ≥ 7. Equivalently the maximum is 2n+1−2α with 1/α = Σⱼ₌₁ⁿ binom(n,j)/(2j−α), 0 < α < 2.

This settles the full-Schmidt-number detection boundary in arbitrary dimension 2ⁿ. A spectral distribution on signed frequencies congruent to 1 modulo 8 gives a one-dimensional supporting-line bound, with a uniform integral remainder for the infinite range.

The remaining intermediate ranks are not settled. The finite certificate is part of the proof and uses ordinary Python with assertions enabled.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Jiang Han, #7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) derived the singular-vector reduction and secular equation and proved the cutoff for n=2,…,6. I reuse this starting point. The signed support argument and all-n extension are the additions here.

[Goel et al., Eq. (7) and Appendix D](https://arxiv.org/abs/2608.02439), [Han, pinned derivation](https://github.com/minalinsky0912/pc-6940-schmidt-witness/blob/a36716e7b8cfa34dbc8dfb77d4fb2874d7bb14a9/README.md).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
