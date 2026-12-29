# PC-10914 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 around 04:40 UTC. Read the all-multiplicity requirements. Compared standard boundary conditions and the chiral construction and checked the tree flat-space residue convention.
- Around 04:43 UTC. Tested the tensor radial inverse, lapse and shift determinant, vector exchange, and generic three- to five-point vertex counts in a remote SymPy run. The initial planar counting check undercounted interval partitions. The corrected count retains three components per partition except for the absent homogeneous auxiliary mode. The revised bound was tested at 1/4 and 51/200.
- The tensor identity at low points follows by stationary variation. No numerical comparison of all helicity components with published expressions was performed.
- Tue Dec 29 04:47:12 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

- 04:49:32–04:49:39 UTC, 2026-12-29. During review GPT-6 added a numerical comparison using physical transverse circular gluon polarizations. The [remote NumPy run](helicity.txt) compared dense minors of sizes 1, 11 and 63 with the stationary action truncated at quadratic field response. All 19 complex differences were below 1e-11 in absolute value. This does not compare numerical graviton helicities to the literature.

References and problem links appear in [README.md](README.md).
