# PC-2020 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 17:39 UTC. Read the question and its explicit provision for insufficient transfer reach. Identified the common quark/gluon lattice inputs.
* 17:45–17:54 UTC. Retrieved the review, lattice analysis and meson-dominance comparison. Checked supplemental Table III, the common scale, the pion mass and the sign convention for B. Checked the factorization paper’s running and endpoint forms.
* 17:56–17:58 UTC. Compared the twist-three and twist-four evolution factors with Eqs. 97–104. A remote one-thread sweep over the upper windows and marginal parameter changes found a sign issue in quark B and large shape sensitivity in D.
* 17:59 UTC. Added the derivative bounds valid on every upper subwindow and checked the log-power and contamination identities on a second remote run. The verifier and output preserve these intermediate comparisons.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Restricted the central dipole calculation to a shape diagnostic. Used the published z coefficient scales to solve for the nearest error box meeting each corrected slope band. Checked the full quadratic sign at each witness and the cost of reversing the right endpoint on remote CPU. On the fixed 1–2 GeV² window with the stated logs, reaching within 0.5 of the predicted power requires simultaneous z-coefficient shifts of at least 3.107, 1.630, 1.636 and 1.372 marginal-error units in maximum norm for A_q, J_q, A_g and J_g, respectively (rounded). For B and D in both sectors even the exact target 3 occurs inside a 0.42-error box. Their onset remains undetermined. Only A_q excludes the ±0.5 band at 5% under the specified conservative Gaussian test. Finite sampled values do not bound the extrapolated onset from above.
