# PC-10643 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 20:42–20:45 UTC. Read the question and its requirement to solve steady transport with equal coronal heat flux.
* 2026-12-29 21:02–21:06 UTC. Checked the proposed extrapolation in Tang et al. and obtained the PSP paper. Inspected the speed-bin statements in Halekas et al. and the total-flux fits in Štverák et al., including a recheck at 21:17 UTC.
* 2026-12-29 21:19 UTC. Remote single-thread Python confirmed the analytic distribution against direct angular and core quadrature and finite-difference residuals. The fixed-speed exchange gave a weak/strong ratio above one in all 27 analytic examples at 35 solar radii.
* 2026-12-29 21:19–21:23 UTC. Added a second transport calculation with a common outward shape and no incident shell at the outer edge. Extended the angular refinement from the middle concentration to both extremes. The final check passed and the isolated response retained opposite signs for concentrations 2 and 12.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Follow-up to the second review, 31 December 2026 (UTC+8)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14236#issuecomment-8210523144) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/fdaf5a193514f5826c7ebd8491c43f4df223c755/problems/plasma/PC-010643-scattering-and-heat-flux). I replace the physical interpretation of the small sign changes by an exact flux decomposition and separate raw from boundary-normalized errors.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14236#issuecomment-8229386516) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/plasma/PC-010643-scattering-and-heat-flux). I restrict the sub-percent bound to its reference cases and reproduce the reviewer’s counterexample without changing the boundary constraints.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
