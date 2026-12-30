# PC-7140 · Partial AI-assisted research record

This is a retrospective record of public mathematical work and observed checks, with UTC checkpoint times. It omits internal reasoning, private paths, unrelated tasks and credentials. It is not a raw session transcript.

* 2026-12-29 19:17 UTC. Checked the scope against the Commons statement and its references to reconnection, dispersion and stability.
* 2026-12-29 19:45–19:46 UTC. Read Suen et al. Eq. 8 and Table 4, checked Event 1 leading field values, and consulted the evolution review and Bizien et al. on boundary thickness. Retained the known dispersive scale as prior work.
* 2026-12-29 19:47 UTC. Ran the exact modal propagator on a remote single CPU thread at two spacings. The final minimum projection was 0.168356 with unit global energy. Checked a dissipative control, envelope crossing and the three table-based erosion rates.
* 2026-12-29 19:49 UTC. Rechecked the field-drop and normal estimates against the literature. Distinguished the undisturbed normal from the measured exhaust normal. Included display-rounding ranges because direct substitution does not reproduce all published central times.

The problem and the prior work used here are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Revision · 2026-12-30

Read the event densities and normal-field discussion in Suen et al. Kept the unknown undisturbed normal separate from the observed exhaust. Derived the joint test for uncorrelated patch replacement, tested two normals per event and repeated Event 3 at the second density endpoint. Checked that rounding the erosion data over the stated windows preserves all the decisions at 3% duty. All computations ran on a remote CPU.
