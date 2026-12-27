# PC-9652 · Two-site energy amplification by removing all terms internal to small blocks

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9652) · partial result

For a supplied partition into logarithmic-size blocks with $B>0$ crossing terms out of $m$, I give a polynomial-time reduction to two-site positive contractions with normalized NO energy at least $\min(1,(1-\delta)mb/B)$, with fixed or inverse-polynomial loss $\delta\le 1/2$. The YES threshold stays negligible. In particular a noncommuting chain gains a logarithmic factor up to saturation.

This gives constant soundness whenever an efficient partition has $B=O(mb)$. Each quotient edge is the pullback of a single crossing interaction by two local filter-and-reset channels. Exact zero energy is preserved.

The gain is controlled by the size of the interface. General bounded-degree graphs and repeated amplification with bounded site dimension remain open.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Aharonov, Arad and Vidick](https://arxiv.org/abs/1309.7495), [derandomized tensor amplification](https://arxiv.org/abs/2510.01333), [combinatorial soundness](https://arxiv.org/abs/2610.04952), [detectability lemma](https://arxiv.org/abs/1602.01210).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
