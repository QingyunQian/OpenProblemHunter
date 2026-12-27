# PC-14477 · Spectral and purity bounds on every qubit layer of an eight-party six-level perfect tensor

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14477) · partial result

For every local identification of each six-level site with a qubit and a qutrit, any AME(8,6) would have layer Schmidt rank at least six and qubit-layer purity at most $(203-25\sqrt{57})/80<0.178177$. At rank six the smallest squared Schmidt coefficient is at least $(\sqrt{57}-7)/8$. A robust inequality forces a sum of normalized quartet purity defects of at least $4/1255$ at rank at most five.

These necessary conditions apply in any local splitting and require no stabilizer symmetry. The proof applies to general four-uniform eight-qubit mixed states. It combines a Pauli operator identity with a two-copy estimate on the spectral tail left after removing five eigenvectors.

The existence question is open. This is a necessary condition for any candidate, with a quantitative obstruction for low-rank constructions. I checked the accessible literature and notes, without access to the entire Left to Solve discussion.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Joint derivation with GPT-6.3 Astra, exploratory SciPy linear programming and an independent exact Python certificate. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier solution under either identifier in the accepted list or the all-state issue search. The starting points are cited below.

[Rains, shadow enumerators](https://arxiv.org/abs/quant-ph/9611001), [Miller et al.](https://arxiv.org/abs/2408.16914), [mixed states](https://arxiv.org/abs/1906.01311), [Zhang et al., Example 3](https://arxiv.org/abs/2408.15515) and [cngilliland's public notes](https://gist.github.com/cngilliland/2faa41c6970a3632d4c4932558aac6e1).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
