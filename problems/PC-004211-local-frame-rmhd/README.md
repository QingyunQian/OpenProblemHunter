# PC-4211 · A controlled local-field RMHD equation with the full high-pass field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #3191](https://github.com/OpenRSI-Foundation/physics-commons/issues/3191) · full solution · [Revised statement and proof](proof.md)

For a compact radial filter, using concentric isotropic patches and keeping the entire high-pass field, the rms residual in the moving Elsässer equations in units $u^2/\ell$ is $O(\ell d^2/(\Delta u^2)+(u/V)(d/u)^2+\zeta)$ under the derivative, stress and forcing bounds in the proof. For $d/u\lesssim(\Delta/\ell)^h$, $0<h<1/2$, $1\ll\Delta/\ell\ll(u/V)^{-1/(2h)}$ and $\zeta=o(1)$ it vanishes even when $d/u$ grows. The local propagation speed is retained and the pressure force uses a fixed transverse inverse on localized data.

## Changes after review

The same isotropic geometry is used throughout. The high-pass Newton kernel has compact support, and the transverse replacement uses a global multiplier on a cut-off tensor with an $O(d/V)$ angular variation across the full patch. The earlier blanket obstruction is withdrawn. Dropping intermediate advection when evolving a finer remainder would be a separate approximation. Relative comparisons require nondegenerate retained terms, as specified in the last section.

## Reproduction

Run python3 multiplier.py for the new symbol check and python3 check.py for the six earlier diagnostics. See multiplier.txt and replay.txt. The analytic argument supersedes the old patch estimates.

[Revision checks](revision.jsonl) record a limited verification session. [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/2e2c0f5d0d2d2f4cae024ec9c30288f4197bd9eb/problems/PC-004211-local-frame-rmhd) preserves the original submission and provenance. This statement and the linked proof govern the current submission. Earlier logs, traces and benchmarks document their original versions.

OpenAI GPT-6 via Codex assisted with the revision. The earlier trajectory is linked in the issue. No complete export of the revision session is included.
