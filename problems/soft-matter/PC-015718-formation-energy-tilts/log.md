# PC-15718 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 18:00–18:05 UTC. Located the original pinching study and read the independent 2D/3D comparison and the thermal excitation work. Checked the definitions of ensemble means, the temperature scale and the distinction between a count and a quartic coefficient.
- 18:06–18:08 UTC. Inspected published Fig. 9 and its characteristic-frequency comparison. Identified separate data series for the mode estimator and the dipole frequencies. Checked the sticky-sphere follow-up for an interaction dependence.
- 18:30–18:34 UTC. Retrieved the three articles listed with PDF digests in the README and rendered the indicated crops. Recorded marker coordinates, including both axes where the temperature schedule was inferred. Kept the sticky-system frequency normalization in both factors so that it cancels.
- 18:35–18:38 UTC. Ran a first fit, then corrected the matching of Fig. 4 frequency points to the reciprocal-temperature grid of Fig. 5. Added common-interval fits, the independent Fig. 9c comparison, neighboring secants and reading sensitivity.
- 18:43 UTC. Added a discrete quadrature check of the general Laplace identity using direct sixfold enumeration and a separate numerical derivative. It is solely an algebra test. No physical parameters are fitted to this quadrature.
- Tue Dec 29 18:44:03 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

Repeated the numerical checks on remote CPU. A finite two-population landscape gives the count slope Δ(1−p) plus a finite-size correction of order 1/M while a separate structural population changes the pinching scale. An exact variance mismatch measures deviations. The published cold-window decomposition is 4.71 − 1.43 = 3.28. The model takes Δ as input and does not predict the soft-sphere value near 3.3 from its microscopic interactions.
