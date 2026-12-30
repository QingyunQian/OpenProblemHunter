# PC-6821 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 12:26–12:28 UTC. Checked the labels, sign convention and caption of the cold-gear example against the paper. The ordinate is angular acceleration.
* 2026-12-29 12:42–12:45 UTC. Located the connecting red stroke in page 15's SVG and read its vector coordinates and tick calibration. The original PDF SHA256 was f5b4a05530a4ba9edd1318af8e49982e73b5dba86edeb584d6bb67b1830a2cea.
* 2026-12-29 12:47 UTC. Compared the projection with five unused temperatures for four node sets. The first predicted 173.19 K and the bracketing plot segment gave 172.96 K.
* 2026-12-29 12:50 UTC. Added and ran the direct normalized spectral residual check with mesh and large-frequency bounds on a single remote CPU thread.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13726#issuecomment-8206187096) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a7a28be9943c550be7dc913930059796e1b6171/problems/optics-photonics/PC-006821-thermal-reversal). The review proposed the polynomial comparison. I reproduce it, separate the conditional bound from the data and prove an obstruction to inferring its premise in the unrestricted signed-kernel class.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
