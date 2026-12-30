# PC-14709 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 13:10–13:18 UTC. Consulted the original HTML and PDF, particularly the 3D power law and crossing-duration convention in Eqs. (14)–(16), and checked the context of the early-saturation alternative.
* 2026-12-29 13:19 UTC. Implemented and evaluated the local drift, mass Jacobian and two coherence gates on one remote CPU thread. Three independently integrated mass-label averages were 0.3214211, 1.1246292 and 0.8461539 eV at the reference mixing.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Removed the assumed one-AU spatial veto from the main calculation and recomputed the 2.5 km/s comparison, retaining the former cut as an explicit sensitivity case only.

## Revision · 2026-12-30

The mass-weighted crossing integral gives mixing limits of 5.75, 2.39 and 2.92 in units of 10⁻¹² at masses 0.9, 2 and 3.2 in units of 10⁻¹³ eV. No spatial coherence threshold has been derived. Without the hypothetical one-AU veto, 2.5 km/s no longer removes the bound at the higher masses. These numbers assume that the local sustained-heating prescription applies.
