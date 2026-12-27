# PC-15292 · When two-site overlaps force commuting four-qubit terms into Pauli form

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15292) · partial result

For commuting terms of locality at most four, suppose each pair of terms meets in at most two sites and each site pair occurs in at most two terms. If every used qubit is nonclassical and participates in at least five terms, one choice of local bases simultaneously turns all terms into weighted Pauli strings plus scalars. The energy decision is in NP.

The proof needs no embedding or rank restriction. A counting argument eliminates conditional interactions on overlaps. The NP bound also survives arbitrary additional local terms on a total of O(log n) qubits, even when those additions fail to commute.

The result requires the incidence and local-axis conditions in the manuscript. General commuting Hamiltonian hardness, including arbitrary four-local terms, remains undecided here.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Bravyi and Vyalyi](https://arxiv.org/abs/quant-ph/0308021), [Aharonov et al.](https://arxiv.org/abs/1803.02213), [Bostanci and Hwang](https://arxiv.org/abs/2410.10495), [recent complexity context](https://arxiv.org/abs/2609.38957).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
