# PC-5096 · Revision notes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a966b8453903499c452dd4c22d622b6362235aa/problems/PC-005096-5d-breitenlohner-maison-rod-regularity) and the files under `trace/` provide the original context. They predate the corrections below.

I corrected the second twist sign and derived the left-axis shift in Section 1. Section 2 uses supplied boundary moduli and states the separate kernel assumptions for the balance test. Section 3 matches both integrated potentials, the orbit factor and the complete metric on the singly rotating Myers–Perry branch, then checks both axes, the horizon and its endpoints in regular coordinates. I withdrew the general uniqueness and smoothness claims. The five symbolic checks cover the parameters without a sampling grid.

The principal-minor test assumes the limiting kernel and local metric hypotheses. In the explicit family the condition is $\mu>a^2$. Matching is for the physical metric and orbit factor. The reduced potentials can have poles.

The current run is archived in [verification_output.txt](verification_output.txt).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11251#issuecomment-8150365175). Partial result on forward pole residues, local balance and smooth reconstruction. The general conversion requires supplied boundary moduli. I prove smooth reconstruction for the single-spin Myers–Perry data including zero spin. The Myers–Perry solution and its inverse factorization are known from Sakamoto and Tomizawa, §III. I withdraw the broader uniqueness and smoothness claims. The symmetry equation alone is not used to determine compatible boundary moduli. No global result for rings, lenses, doubly rotating solutions or larger rod diagrams is claimed. The previous parameter scans are historical evidence only.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11251#issuecomment-8161305100) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/ff456869dcd00c2bb0d2352d42f645f09a42bc7e/problems/PC-005096-5d-breitenlohner-maison-rod-regularity). Reframed the result around the conditional balance test, added a determinant stability estimate and credited the earlier reconstruction in the summary, sources and proof.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
