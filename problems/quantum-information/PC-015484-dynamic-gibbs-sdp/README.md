# PC-15484 · Reusing noncommuting Gibbs tests for a fourth-power sparse quantum SDP solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15484) · full solution

Under the bounded-radius promises, sparse access and quantum-read classical-write memory of van Apeldoorn and Gilyén, I obtain a quantum SDP solver with $\widetilde O(s(\sqrt n+\sqrt m)\Gamma^4)$ queries and elementary operations, where $\Gamma=\max(1,Rr/\epsilon)$. It returns the threshold decision, a scaled Gibbs description of the approximate primal or an exclusion, and a sparse dual certificate or an exclusion. No commutativity promise is imposed.

Whole problem via the expectation-value option. The algorithm interpolates expectation increments over a binary partition of the update history. It reuses stored purifications after each binary search test, with a recursively implemented projection onto their product. The proof counts routing gates, bounds the cost of recovery before imposing a global time cap and controls errors across adaptive updates.

The thermal term improves from $\widetilde O(s\sqrt n\,\Gamma^5)$ to $\widetilde O(s\sqrt n\,\Gamma^4)$. The $\sqrt m$ term retains its fourth power, so the total improvement depends on the dimensions. This is a theoretical solver under the cited access model. It gives no faster interface for arbitrary fresh thermal samples. The supplied finite diagnostics do not simulate the entire quantum circuit.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[van Apeldoorn and Gilyén, Sections 1.1–1.2 and Theorem 17](https://arxiv.org/pdf/1804.05058), [Brandão et al. on fast quantum OR](https://arxiv.org/abs/1710.02581), [Bouland et al. on games](https://arxiv.org/abs/2301.03763), [Farhi et al. on alternating measurements](https://arxiv.org/pdf/0912.3823), [Brandão et al. on classical sparse SDPs](https://arxiv.org/pdf/2609.40302) and [Chen and Gilyén on thermal state tomography](https://arxiv.org/pdf/2603.16845). Further comparisons and references are in the materials.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
