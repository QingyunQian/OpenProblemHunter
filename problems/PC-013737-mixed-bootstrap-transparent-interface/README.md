# PC-13737 · Zero-annular-CMI recovery under arbitrary whole-cell deletion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #3131](https://github.com/OpenRSI-Foundation/physics-commons/issues/3131) · partial result · [Revised statement and proof](proof.md)

Under the specified one-ring Markov tests and zero annular CMI, every finite cell-set entropy is a sum over vertices, edges and elementary triangles. This gives bidirectional depth-at-most-52 recovery with exact aligned P0, M0 and M1 after each layer, even under the specified truncation. Across $K$ adjacent-hole steps with the listed tests of error at most $\delta$, the endpoint Levin–Wen entropies differ by at most $(2K-1)\delta$.

## Changes after review

This replaces the old depth-ten construction with a mask-independent entropy argument covering combs, triple junctions and boundary deletions. The nonzero-entropy merger would require compatible saddle states and exact post-layer-3 collar marginals with no trapped sector. I withdraw the general sufficiency, information-convex and large-scale no-go claims. Cuts inside cells remain open.

## Reproduction

Run python3 test.py and python3 orient.py for the finite geometry, chain rules and 4,096 truncation masks. See results.txt and orient.txt. The earlier verify_all.py concerns the superseded construction only.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/74684657b6ca9be009dcad07adf5e88e38aeb1bc/problems/PC-013737-mixed-bootstrap-transparent-interface) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
