# PC-7138 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 22:37–22:49 UTC. Checked the four linked studies including prior velocity-condensation tests and reviewed the requested weak compressibility and forcing.
* 2026-12-29 22:50–22:51 UTC. A preliminary 24-cubed run at time step 0.02 failed the numerical guide cancellation assertion and was discarded. A new run at 0.01 retained the guide-plane and comparison sectors. The fourth-order damping pilot gave a strong plane contribution but a steep small-scale rolloff.
* 2026-12-29 22:55:11 UTC. Started the reported paired 30-cubed calculation at time step 0.008 with sixth-order damping. Its results use only this configuration.
* 2026-12-29 22:58–23:02 UTC. Read the paired outputs. The residual ratio was 0.496131 in the full forcing case and 0.043515 in the suppressed-plane case. The code checked discrete modal closure including storage.
* 2026-12-29 23:02:36 UTC. Recomputed slope contributions using the printed output. Mode removal in the diagnostic changed the slope from −1.299 to −0.914 for the restrictive subset. Documented the time-block variation and limits of the octave comparison.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14320#issuecomment-8211670612) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/c4d370ed477bd74dcc91d2ed7638a59662381ef7/problems/plasma/PC-007138-signed-elsasser-budget). The new block audit measures the drift identified in review. Cho and Lazarian studied forcing and condensation. The contribution here is the signed decomposition with the storage term retained.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
