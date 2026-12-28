# PC-9837 · Conditional one-clean-qubit sampling from hard single-bit decisions

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9837)

**Partial result.** Assuming constant-error average-case hardness of the individual DQC1 decision bit, K = 1 already gives the efficient-ensemble implication. Multiplexing K = O(l) decisions spreads mass over 2K outcomes and permits a simultaneous-prediction argument.

A conditional reduction only. No derivation of the average-case assumption from a standard worst-case separation is supplied.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10733#issuecomment-8137640147) points to [Fujii et al.](https://arxiv.org/abs/1509.07276) on clean-qubit decision classes and [Morimae](https://arxiv.org/abs/1704.03640) on sampling hardness. Neither supplies the assumed efficiently generated hard distribution of single promise bits used here.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Knill and Laflamme](https://arxiv.org/abs/quant-ph/9802037), [review of computational advantage in quantum random sampling](https://arxiv.org/abs/2206.04079).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10733#issuecomment-8137640147) · [Revised argument](proof.md)
