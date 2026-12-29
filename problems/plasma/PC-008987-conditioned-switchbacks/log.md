# PC-8987 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 12:57–13:01 UTC. Checked the original sliding vector mean, strict angle cut, event averaging and the three radial exponents in Table 1. Distinguished them from the approximate −4 reference.
* 2026-12-29 13:04 UTC. Implemented the periodic four-state construction and shifted box integrals. The first run revealed an invalid array axis for a single mean vector.
* 2026-12-29 13:05 UTC. Corrected the axis and reran remotely on one CPU thread. The equal-transverse model gave −3.95571, with both unconditional slopes −3. The feasibility family reproduced the prescribed slopes also with varying tilt.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
