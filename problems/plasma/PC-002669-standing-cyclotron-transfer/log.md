# PC-2669 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 15:06 UTC. Checked the problem, the source correlation interval and Appendix B's four sample positions.
* 2026-12-29 15:11–15:12 UTC. Evaluated the Maxwellian dielectric root and the finite-window response. The line centre and half-space tests differed at negative z.
* 2026-12-29 15:13 UTC. Independently integrated finite-amplitude backward characteristics. The central signs changed on reducing the drive.
* 2026-12-29 15:14–15:17 UTC. Ran the archived verifier on one remote CPU thread. Confirmed convergence of the linear quadrature, the four sign pairs in the 80-slice calculation and the magnetic-force intervention.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13878#issuecomment-8207283620) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/f673c9516f237959073c08031c4e7320118b8d71/problems/plasma/PC-002669-standing-cyclotron-transfer). The review identified the frequency mismatch. I separate eigenmode ratios from a real-frequency drive, compare ten speeds at four positions and integrate both sides with two quadratures and a weak-drive control.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
