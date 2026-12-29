# PC-3735 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 15:25, read the question, [Appendix I of the motivating paper](https://arxiv.org/pdf/1910.14052), and searched for thermal instanton determinants with general boundary twists and chemical potential. Checked [Korthals Altes and Sastre](https://arxiv.org/pdf/1406.6911), especially Eqs. (34), (62), (73)–(76). The adjoint twist formula has a bulk term, but the fixed fundamental image has only a surface contribution. The massless real-fugacity sum diverges and was excluded as an evaluation method.
- By 15:26, checked the scope of the [zero-mode literature](https://arxiv.org/abs/1305.1241), isolated the prime and wrote a three-shift regulator with an absolutely convergent heavy-field remainder.
- 15:26:44, ran Python 3 on a single remote CPU thread. All kernel tests passed. Across 12 imaginary-axis tests with 100000 image pairs the largest observed error was about 3.96e-9, within the explicit tail bound. The Cauchy-integral check passed.
- By 15:28, wrote out the bridge estimate for the noncompact cylinder, relative determinant trace prescription and rectangle continuation. The verifier checks normalization and auxiliary identities. It is not a numerical diagonalization of the Dirac operator.
