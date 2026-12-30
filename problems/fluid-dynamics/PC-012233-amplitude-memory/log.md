# PC-12233 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 20:43 UTC. Read the problem and the motivating study. Identified the connected modulus covariance and the minimum of the signed logarithmic derivative as separate observables.
* 2026-12-29 21:19–21:30 UTC. Checked the cited review and the simulation paper, especially Figs. 10–12. Implemented the amplitude projection, the explicit low-advecting-mode convolution and an angular-mean control.
* 2026-12-29 21:32–21:34 UTC. The first single-thread remote simulation completed. The pressure-gradient projection and amplitude residuals were below 1e-15. A separate fit and derivative check found small common-mode contributions to the slower covariance, disfavoring a purely shell-wide modulation.
* 2026-12-29 21:37–21:43 UTC. Varied viscosity, time step and starting field in a second calculation. The transfer sign reversal persisted, but the lowest shell reached negative connected covariance.
* 2026-12-29 21:44 UTC. Repeated both tabulation checks with a weak-signal exclusion for log fits and a first-peak search restricted to scaled lags below 3, avoiding spurious maxima near a zero. Both summaries passed.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Follow-up to the second review, 31 December 2026 (UTC+8)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14262#issuecomment-8211023878) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/a3376bd08b33f0ed3e564c72f5e8773ffc35335f/problems/fluid-dynamics/PC-012233-amplitude-memory). The new calculation reports both centerings, separates their zero-lag variance exactly and reruns the longer seed-777 test. The earlier per-mode summaries are superseded.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14262#issuecomment-8229388152) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/fluid-dynamics/PC-012233-amplitude-memory). Eight runs at the same duration now give between-seed uncertainty, censoring counts and within-seed centering contrasts.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
