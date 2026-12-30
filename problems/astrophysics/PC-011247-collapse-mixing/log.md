# PC-11247 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 11:57–12:00 UTC. Read the question, its prior-results notes, the collapse study and the review abstract. Checked that the requested comparison concerns slower compression even with no dynamo.
* 2026-12-29 12:01–12:03 UTC. Reduced the perpendicular-field induction equation and isolated the strictly positive higher-shell loss relative to an unmixed initial eigenfunction. Implemented simultaneous nonlinear vorticity and four magnetic evolutions.
* 2026-12-29 12:03–12:04 UTC. Ran the three resolutions on a single remote CPU thread. Positive-diffusivity exponents changed by at most 0.000013511 on the last refinement. The ideal variance control and integrated dissipation tests passed.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

In the planar collapse model, mixing increases the loss of the mean-zero axial fluctuation relative to direct diffusion of the initial mode. A uniform axial field undergoes exactly flux-frozen compression. The normal field is a passive scalar in the rescaled variables. The fixed-time deficit disappears in the ideal limit, so high magnetic Reynolds number amplification remains open.
