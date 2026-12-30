# PC-5790 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 22:42 UTC. Read the question including the requirement to separate acceleration from motion away from the acceleration sites.
* 2026-12-29 22:49–22:51 UTC. Retrieved jet literature including the Centaurus A emission models, Kim et al. and Walker et al. Checked that the M87 center-to-limb statistic in Kim et al. used integrated flux, and used it only to set a contrast scale.
* 2026-12-29 22:52:36 UTC. Evaluated the radial conservation law on 120 control volumes under three injection fractions and checked the polarized synchrotron kernel by numerical integration at two radii. The calibrated external-tracer test returned a standard deviation of 0.03334 in 2,000 draws.
* 2026-12-29 22:53–22:56 UTC. Checked radiation conventions and prior work on nonuniform synchrotron and inverse-Compton emission. Documented required energy-boundary conditions and distinguished synthetic noise from observational errors.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14306#issuecomment-8211468780) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8cf5eb5fd236c8ceb39ca919da58fe682a336067/problems/astrophysics/PC-005790-jet-injection-ambiguity). The review identified the transport scale issue. I derive and attain limiting inequalities for spatially variable diffusion, including exact saturation of the Bohm cap.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
