# PC-13322 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 13:10–13:16 UTC. Located the original shear-driven scenario and the open comparison across a full reversal. Selected a planar incompressible MHD test with passive layer markers.
* 2026-12-29 13:38–13:39 UTC. A pilot with separation 1.25 gave local dye overlap only .0176 by time 6. Reduced the close separation to .8 to test actual contact, retained the wide control and fixed the minimum cut length in physical grid units.
* 2026-12-29 13:40–13:50 UTC. Evolved both spacings at both grid sizes on one remote CPU thread with NumPy 2.2.6 and SciPy 1.15.3. Final near overlap was .1484 at both resolutions. All four runs completed.
* 2026-12-29 13:51 UTC. Compared the output to diffusion-only overlap and subtracted early contrasts. The final differences of contrasts were +.0521 and +.0539. At the onset of substantial overlap the sign was resolution sensitive.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13794#issuecomment-8206812272) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/b1d29ad55f58c80ee88eef11cb998bc0d859f618/problems/plasma/PC-013322-interacting-kh-layers). The review proposed the two perturbations. I reproduced both, proved the flux-function obstruction and removed the general interaction claim.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
