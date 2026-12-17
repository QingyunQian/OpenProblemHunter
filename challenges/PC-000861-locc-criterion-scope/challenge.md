# [Challenge] PC-861: Distinguish the two-qubit rank obstruction from complete LOCC tests within subclasses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000861) asks for necessary **and** sufficient conditions, then says “Criteria are known only for two-qubit states and special families such as Werner or Bell-diagonal states”. This can be read as saying that arbitrary pairs of mixed two-qubit states already have such a decision test. The two-qubit reference cited on the card explicitly separates a one-way obstruction for general entangled pairs from equivalences within certain families.

Suggested replacement for that clause: “For entangled two-qubit states, a decrease in rank rules out conversion even by separable operations. Exact LOCC tests are available within particular subclasses, including Werner states, Bell-diagonal states and rank-two maximally entangled mixed states (MEMS).” If a complete test covering arbitrary mixed two-qubit pairs is intended, please identify its theorem and hypotheses separately. The general problem and the listed restricted results can stand.

## Evidence and references

1. Y. Lin, [arXiv:2402.08166, 13 Feb 2024](https://arxiv.org/abs/2402.08166), [Lemma 1, p. 2](https://arxiv.org/pdf/2402.08166#page=2) assumes entanglement of both two-qubit states. [§IV, p. 4](https://arxiv.org/pdf/2402.08166#page=4) enumerates the three within-family equivalences and identifies only sufficiency for the protocol on general MEMS.
2. A concrete check of the distinction uses $W(p)=p|\psi^-\rangle\langle\psi^-|+(1-p)I_4/4$. For $p=1/2$ and $3/4$ both states have rank four and are entangled. The eigenvalues of the partial transpose are $(1+p)/4$ three times and $(1-3p)/4$ once. Thus the partial-transpose trace norms are $5/4$ and $13/8$. The forward conversion is impossible despite satisfying the rank condition. Indeed, conjugating a deterministic separable channel by partial transpose on input and output replaces each product Kraus operator $A_i\otimes B_i$ by $A_i\otimes\overline{B_i}$, still a trace-preserving Kraus family, so the Hermitian trace norm cannot increase. The reverse direction works by keeping the input with probability $2/3$ and preparing $I_4/4$ otherwise.
3. For context, [I. Ghiu, arXiv:1008.2941v3, 15 Sep 2010](https://arxiv.org/abs/1008.2941) identifies a gap in the proof of the earlier general claim in Li's Theorem 2.6. The narrow correction here concerns what the cited source establishes. The example illustrates the missing converse to the rank test alone.

[Founding catalogue at the reviewed revision](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/2cfa25802b692baa58e9cfe6f08c22bea50390ae/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
