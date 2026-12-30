# PC-9550 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 09:00–09:04 UTC. Checked channel, pipe and periodic examples and their distinctions. Derived the finite-time positive response test, a relative-entropy exclusion and the growing-box tail criterion. Checked pointwise identities and homogeneous shear responses.
- Tue Dec 29 09:04:28 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

The finite-time contraction test eliminates the conformation tensor for trial velocities. The residual, trace compatibility and zero-infimum formulation still require a nonlinear wave search. Checking decay of the reduced solution likewise presupposes a family of waves. Only the separate small-deformation exclusion gives a direct test on the base in its nondiffusive, zero-inertia linear sPTT regime. General onset and localization from the base data remain open.
