# PC-5122 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 08:07–08:23 UTC. Read recent indicator and energy-budget sources, inspected the pinned annual forcing and temperature series and the dated ocean inventory rows. Converted the two inventory increments to global-area fluxes.
* 2026-12-29 08:47–08:49 UTC. Ran a preliminary midpoint-temperature screen on a remote CPU. Its finer grid admitted 872 histories. Replaced midpoint temperatures by exact annual integrals to match the requested averaging.
* 2026-12-29 08:54–08:55 UTC. Reran the two resolutions and endpoint matrix-exponential checks with exact window integration. The final finer grid admitted 867 histories and yielded the 1.1466–2.2860 K central-forcing envelope.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.
