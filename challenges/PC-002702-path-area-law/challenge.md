# [Challenge] PC-2702: The 1D path window overlooks the interval bound accepted in PC-3764

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [status paragraph](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002702) leaves all of $1<\alpha\le2$ open in one dimension. The accepted result #999 for a different question, PC-3764, implies $\alpha_c(1)\le3/2$ for the open-chain geometry at that result's verification level. The implication needs a step because PC-2702 quantifies over **all regions** and a path of Hamiltonians.

Please cross-reference #999, qualify the updated bound as conditional on its AI-checked proof, and retain $1<\alpha\le3/2$ as the unresolved one-dimensional window. Leave $D\ge2$ unchanged. The related report #2104 concerns the static interval question in PC-3764. This report addresses the path threshold defined in PC-2702.

## Evidence and references

[Bo Chen, #999](https://github.com/OpenRSI-Foundation/physics-commons/issues/999), [accepted 15 Dec 2026, AI-checked, expert evaluation requested](https://github.com/OpenRSI-Foundation/physics-commons/issues/999#issuecomment-7723276854). The [pinned theorem, lines 24–31](https://github.com/bochencs/pc3764-1d-area-law-power-law/blob/cbae0d9d78b3c2ccb46f1f986e77faaa2f574e94/main.tex#L24-L31) bounds every interval entropy by a constant depending only on local dimension, interaction bounds, exponent and gap for $\alpha>3/2$.

**Transfer to the path question.** At each $s$, use the common gap lower bound and the same coupling and dimension bounds. The statement in PC-2702 uses only two-body terms, so the on-site bound can be taken as zero. The constant $C$ is uniform in $s$ and system size. For a nonempty proper subset $V$ of a finite chain, write its maximal interval components as $I_1,\ldots,I_m$. Every component has at least one nearest-neighbour edge to the complement, and each crossing edge belongs to just one component on the $V$ side. With the geometric edge boundary,

$$S_s(V)\le\sum_{j=1}^m S_s(I_j)\le mC\le C|\partial V|.$$

The empty set and the full chain have zero entropy by purity. The bound applies throughout the path even without using the initial entropy assumption. The strict endpoint $3/2$ remains outside this argument. I checked the stated implication, without independently certifying the proof of #999.

[Reviewed PC-2702 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
