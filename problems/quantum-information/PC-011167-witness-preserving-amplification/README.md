# PC-11167 · Amplifying arbitrary local effects on one witness with a pairwise-independent sampler

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11167) · partial result

For an average of m positive contractions of locality k with thresholds a<b and Δ=b−a, the gap can be amplified to 1/3 versus 2/3 on the same n witness qubits. Locality is O(kb/Δ²) and the number of terms is O((m+b/Δ²)²). Circuit implementations with compilation error allow 3/8 versus 5/8.

With circuit descriptions this makes inverse-polylogarithmic and constant gap hardness equivalent at polylogarithmic locality. No commuting layers, projectivity, or near-zero YES threshold are needed. The tail estimate works on the top eigenvector of the tail effect even if the input terms fail to commute.

This does not construct the weak PCP from arbitrary QMA. The transformation needs succinct local descriptions. It need not output dense matrices and it may incur polynomial locality from an inverse-polynomial starting gap.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

No earlier Commons solution under either identifier was found. [Bergamaschi et al.](https://arxiv.org/pdf/2510.01333) already give a weak-PCP amplification route and discuss pairwise independence. This version treats general positive effects and general relative YES energies by a one-register operator bound.

[Anshu et al.](https://arxiv.org/abs/2309.16475), [Bergamaschi et al., Assumption 7.1 and Theorem 7.3](https://arxiv.org/pdf/2510.01333), [Marriott and Watrous](https://arxiv.org/abs/cs/0506068).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
