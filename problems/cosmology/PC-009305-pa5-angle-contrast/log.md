# PC-9305 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 15:19–15:21 UTC. Checked DR6 Eq. (9), the four-angle fit and the later PA5 comparison.
* 2026-12-29 15:25–15:44 UTC. Reviewed the NASA release structure and retrieved the baseline array-band spectra and covariance blocks.
* 2026-12-29 15:47–15:49 UTC. Checked the figure path calibration, computed the direct EB minus BE projection, excluded the feature near 1850 and tested nested-fit and positive-semidefinite covariance bounds on a remote CPU.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

The PA5 data quantify a differential band angle and constrain its response to changing the multipole range. They do not distinguish a particular hardware cause. Identifying that cause remains open.
