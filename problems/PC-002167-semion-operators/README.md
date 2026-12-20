# PC-2167 · A spin-covariant eigenbasis realization of length-changing spinon maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons #3576](https://github.com/OpenRSI-Foundation/physics-commons/issues/3576) · partial result · [Revised statement and proof](proof.md)

The columns $v_{s,t}=U_s|t\rangle$ form a complete orthonormal eigenbasis of $H$, and the insertion maps are explicit weighted sums of outer products between eigenvectors at adjacent lengths. A change of spin-multiplicity basis acts by $(B^\dagger)'=V_L B^\dagger V_{L-1}^\dagger$, leaving the spin-summed $N_k$ and spectral formulas invariant.

## Changes after review

This is eigenbasis relabelling. Gram–Schmidt choices affect the spin-resolved labels, number operators and products. The proof now gives an explicit three-run example. A canonical microscopic choice beyond this formal realization remains open.

## Reproduction

Run python3 check.py for the finite-size checks through length 8. See replay.txt.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/604d65b5c92c6c00201f8a53811d50e4e15512f1/problems/PC-002167-semion-operators) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
