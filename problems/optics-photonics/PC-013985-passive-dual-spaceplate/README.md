# PC-13985 · A passive two-layer spaceplate with a uniform visible-band phase certificate

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13985) · full solution

For any one chosen air gap of 1–4 mm I construct two 50 μm layers in a specified passive, causal Maxwell medium. Throughout 400–700 nm and sin θ ≤ 0.2, for both polarizations the power transmission exceeds 0.99999 and the unwrapped angular phase error relative to the axis is less than 0.004 rad. The proof bounds the continuous domain analytically.

This is a mathematical existence construction under the stated passivity condition. It includes material equations, a positive energy estimate, a front-speed bound, a vacuum high-frequency limit at fixed transverse wave number, and nonzero damping and pinning.

The layers require extreme electric and magnetic oscillator strengths, high resonance frequencies and in-plane spatial dispersion. I do not claim an available material or a fabrication route. One fixes the desired gap when constructing the plate.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Original spaceplate paper](https://www.nature.com/articles/s41467-021-23358-8), [visible multicolor design](https://arxiv.org/abs/2312.02378), [anti-optical null medium](https://www.sciencedirect.com/science/article/abs/pii/S0030399225014471) and [bandwidth limits](https://arxiv.org/abs/2201.11340). Ideal matching itself is prior work.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
