# PC-15452 · No square-lattice Nishimori order through p = 0.861 by an exact plaquette comparison

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15452) · partial result

With the specified plus boundary the mean magnetization per site tends to zero for every 1/2 ≤ p ≤ 861/1000. In particular p_N ≥ 0.861. This exceeds the requested strict p > 0.86 milestone for absence of order. A 45-entry rational certificate transfers noisy plaquette estimators to independent half-probability erasures for every exterior-induced prior.

The new local inequality acts simultaneously on all four parity-constrained products. Averaging over a pilot drawn from the conditional prior before squaring reduces the universal comparison to 120 finite matrices. Iteration and nonpercolation at equality give the thermodynamic assertion.

This proves the requested partial-answer milestone. The exact transition and reentrance remain open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no prior PC-15452 submission. [Feng-Yuan Kuang, #8897 for PC-15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/8897) uses black squares, partial replacement and exterior wiring comparisons to obtain (1 + √0.50354)/2 in a related free-box setting. The comparison here is uniform over arbitrary priors and yields 0.861 for the specified plus boxes.

[Abbe and Boix](https://arxiv.org/abs/1806.03227), [Polyanskiy and Wu](https://arxiv.org/abs/1806.04195), [Bollobás and Riordan](https://arxiv.org/abs/math/0410359). See the source notes and research record for the search and comparison.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
