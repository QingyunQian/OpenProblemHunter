# PC-12104 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 08:00–08:04 UTC. Checked the requested incoming-state fidelity, previous QCD resource estimates, the spin channel and generic binary state synthesis. Chose a longitudinally polarized four-momentum packet in a gauge-singlet encoding.
* 2026-12-29 08:07 UTC. Ran a remote single-thread count of the SU(3) links and flavor registers, a 128-case coupled-block projection test and angle-rounding tests through ten data bits. The largest observed sine-to-bound ratio was 0.5257749.
* 2026-12-29 08:08 UTC. Separated the finite-link target and the auxiliary-cutoff stopping rule. Specified the phase convention and the extra error term for a prescribed interpolator.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

The reviewer identified phase freedom in the design example. Replaced the solver-dependent choice by a fixed reference, included the eigensolver error, recomputed all four design counts and exercised invariance and perturbation bounds on 256 complex vectors on a remote CPU. The branch gap and reference overlap remain conditional inputs.

## Second revision · 2026-12-30

The reviewer pointed out the energy-variance obstruction to the assumed overlap at the quoted volume. Withdrew the fixed-overlap design, retained the same physical packet, derived the cutoff as a function of the overlap and reran integer counts on a remote CPU. The four overlap exponents per geometry are sensitivity inputs. No overlap or gap for a physical deuteron was measured in this calculation.
