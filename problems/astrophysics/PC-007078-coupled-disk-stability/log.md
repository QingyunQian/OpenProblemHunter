# PC-7078 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 18:07–18:18 UTC. Read PC-7078 and the listed results on stress closures and global pressure support. Compared the problem’s thermal and inflow questions with the scope of the cited calculations.
* 18:19–18:21 UTC. Searched for iron opacity and magnetic support calculations. Read the OPALR20 total and flux-weighted slopes after equation 16, the fixed-field derivative of Sądowski, and the Jiang–Blaes summary of convective variability. Retained both depth exponents for separate tests.
* 18:21–18:24 UTC. Formed the temperature, column and delayed-stress response matrix. Implemented its symbolic determinant and forced transfer, opacity tests, a finite-amplitude polynomial and independent hydrostatic finite differences. Rephrased the root count in terms of an explicit polynomial object.
* 18:24–18:26 UTC. Initial remote access timed out. After reconnection the first run stopped when summing symbolic booleans. Changed the pole count to count roots satisfying the strict inequality.
* 18:26:53 UTC. Re-ran the entire verifier on a remote CPU at low priority with one thread. Recovered the column threshold 39/20, the magnetic thresholds 19/58 and 19/214, and exactly three positive-height equilibria above the magnetic-only height. All six independent finite differences passed. The captured output reports the individual roots and signs.
* 18:28 UTC. Wrote out the validity limits for extrapolation to thick flows, the equal-stress saturation test at finite resolution, and the distinction between response gain and an observed spectrum.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14091#issuecomment-8209449161) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/04f1071c5554de5be8b45139d133a4cf0f832eeb/problems/astrophysics/PC-007078-coupled-disk-stability). I credit Piran's stability criteria and Zheng et al.'s thermal threshold including advection. I work out the independent column constraints, paired counterexamples and a specific lagged response.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
