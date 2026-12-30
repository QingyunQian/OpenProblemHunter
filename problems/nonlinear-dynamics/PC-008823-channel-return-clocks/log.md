# PC-8823 · Partial AI-assisted research record

A retrospective account of work with GPT-6.3 Astra (xhigh), including public derivations and checks. Internal reasoning and private infrastructure details are omitted.

- 2026-12-29 18:05–18:07 UTC. Checked the coupled drift-kick map and its two principal resonances in the partial-barrier paper and the connection between measured trapping and channel geometry in the billiard work.
- 18:12–18:14 UTC. Simulated three million starts per parameter pair for two widths and two couplings. Recorded time of first transverse and axial access, counts, action displacements and block frequencies. Many long survivors had visited both projections separately.
- 18:16–18:18 UTC. Added the longest uninterrupted axial absence, its overlap with central-frequency blocks, and control runs at zero and intermediate coupling. Recomputed all eight ensembles. Retained raw and finite-time-expansion-selected counts, since the latter can miss weakly chaotic sticky intervals.
- 18:19 UTC. Verified nesting of visit and gap statistics, bounded single-step displacement, and exact agreement of the uncoupled projected records at the two widths after omitting the deliberately different second-action starts.
- Tue Dec 29 18:19:28 UTC 2026. Ran [the verifier](verify.py) on a remote CPU. See [captured output](check.txt).

References and problem links appear in [README.md](README.md).

## Revision · 2026-12-30

Repeated the numerical checks on remote CPU. Projection and gap counts distinguish the practical obstruction to a specified finite-time return. At coupling 0.01 the 579 expanding survivors at 25,000 steps in the localized experiment all had transverse access and an axial gap of at least half the horizon. Geometric entrance flux to the transverse target per unit axial action is constant. This does not determine transport across an intrinsic barrier or the escape tail of a near-regular neighborhood.
