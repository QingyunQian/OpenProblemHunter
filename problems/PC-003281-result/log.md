## Research record

The photonic localizer tutorial motivates the non-Hermitian count. I use the matrix-sign integral and sparse elimination. The contribution is the adaptive certificate using shifted normal matrices, a formal determinant computation on the same separators, and explicit nonnormal resolution costs. No earlier Commons solution was found.

Arithmetic costs count scalar operations at the working precision. Near gap closure both the panel count and bit cost may become large. The attached exact-rational program is a small certificate test using direct polynomial determinants. The large-mesh result is an algorithm and analysis, not an implementation benchmark.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Revision 2026-12-25T12:21:56+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/7072#issuecomment-8058482996)

Added the integral attribution, adaptive count under mesh refinement, and a sufficient fixed-point precision rule with bit costs. The precision proof uses rounded Schur updates with accumulated backward error. The small tests exercise identities and panel counts, without claiming a large sparse implementation.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/f52d6ff6c70fc3fca3ad453f862817845d9e160a/problems/PC-003281-result).
