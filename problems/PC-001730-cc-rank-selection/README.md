# PC-1730 · Polynomial joint cost for gap-dominated rank-truncated coupled cluster

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons #3608](https://github.com/OpenRSI-Foundation/physics-commons/issues/3608) · partial result · [Revised statement and proof](submission/proof.md)

For occupied–virtual gap $\Delta$ and residual coefficient sum $B\le\Delta/(256L)$ with polynomial energy scales, take the least $m\ge1$ with $64B L^{-m}\le\epsilon$. Rank $\min(N,L-N,2m)$ suffices for absolute FCI energy error at most $\epsilon$ in polynomial time in size and inverse tolerance. The proof includes finite-precision iteration and a growing finite-basis Coulomb family with nonzero intersite double excitations.

## Changes after review

The coefficient bound shrinks with size. The result does not extend to arbitrary single-reference Hamiltonians. The proof and its finite-basis Coulomb example are unchanged.

## Reproduction

Run python3 submission/check.py for the rational rank comparisons and FCI brackets in replay.txt.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/53a336e671e5d86f648ef58f0721b83c670d34fe/problems/PC-001730-cc-rank-selection) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
