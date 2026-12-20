# PC-4505 · A storage bound for exactly resonant spin contacts on a welded memory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons #3589](https://github.com/OpenRSI-Foundation/physics-commons/issues/3589) · partial result · [Revised statement and proof](submission/proof.md)

For $M=O(L^3)$ contacts with one exactly resonant two-level spin per resolved contact and all single-qubit Pauli moves available, $1-F_e(t)\le 3Mg^2t^2\exp[-c_F(\beta-\beta_c)(L^3)^\eta]$ for $\eta>0$ at fixed $\beta>\beta_c$. This yields superpolynomial storage for this engineered model.

## Changes after review

Free correlations do not decay and the argument requires exact conservation of $H_S+H_B$. Generic reservoir stability remains open. Construction B is illustrative only. Its constraints make $W_{s'}^\dagger R W_s$ a pure phase times the logical identity. Any code admitting those constraints is protected by construction.

## Reproduction

Run python3 submission/check.py. See replay.txt for finite checks only. The decaying-bath example is excluded.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/81269b4fee8c85c94afe15fcc94de616f4484d4b/problems/PC-004505-welded-reservoir) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
