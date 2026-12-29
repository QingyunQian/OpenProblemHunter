# Revision history

The superseded [original record](https://github.com/QingyunQian/OpenProblemHunter/blob/56ee21f0ff2a1068b89b0192130d10e355e9342a/problems/PC-005105-kklt-reduced-data-penrose-diagnostic/log.md) and the original session material predate the latest review.

The rational proof checks inequalities in the manuscript. The independent complex-potential integration uses finite differences and 2,048 versus 8,192 Runge–Kutta steps. Only the rational inequalities enter the interval argument. The ten conditional bounds are checked by squaring rational numbers.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11055#issuecomment-8174139733) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/56ee21f0ff2a1068b89b0192130d10e355e9342a/problems/PC-005105-kklt-reduced-data-penrose-diagnostic). The new argument constructs data from the radial constraint and verifies the path assumptions off the previously studied A = 146 slice. It retains the earlier withdrawals. The landscape bounds propagate EN's stated input ratios and do not independently check their numerical flux profiles.

Revised with OpenAI Codex (GPT-6 with GPT-6.3 Astra, xhigh, for collaborative revisions). The prior session material is historical.

## Revision work record

Times below are local UTC+8 file creation or edit times on 2026-12-29 for the corresponding research scripts. They date the drafts, not the end of execution. This is a selective work record. It does not replace the original session or purport to be a transcript.

| Time | Script milestone | Observed outcome |
|---|---|---|
| 21:13:18 | Numerical search for a second zero and an uplift making a prescribed point stationary | A=150, shifted sigma 0.985 gave a further zero near 1.05159 and positive radial curvature. |
| 21:23:30 | Rational bounds for A=147, 150, 160 | Both mass eigenvalues and plateau margins positive in all three. |
| 21:24:28 | First interval extension | A direct difference of large terms in the uplift derivative failed to certify its sign for intervals. |
| 21:26:55 | [Revised certificate](certify.py) | The factored derivative and affine N bound certify all 130 subintervals. |
| 21:30:04 | [Independent numerical test](integrate.py) | Complex F-term and direct radial integration gave negative terminal masses for all three profiles. |

The formula for the mass adjustment appears in Section 1 of [the proof](proof.md). The numerical run ends prior to that step. The [raw output](verification_output.txt) includes the conditional Table 2 bounds.
