# PC-6539 · Method and checks

Read Eq. (24), its angular comparison and the published PIMC archive. Checked the header normalization and selected actual reciprocal lattice pairs. Explored different local vertex scales without fitting quadratic labels, then tested Dirac exchange on all available entries with all three legs in the first four shells. Corrected an initial quadrature broadcasting error. Compared a canonical ideal cell with the continuum vertex, propagated joint error boxes by monotonicity and included the less conclusive 20- and 34-electron checks. Notebook excerpts are omitted from the record. To repeat the extraction, place the cited dataset's reweighting.zip under the name rw.zip and run `python3 -IB extract.py` to generate `subset.dat`. The checker uses the supplied copy.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/8221689d80323e7e17af4b0d4ad60a16c801efc7/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

## Revision

I identified Eq. (44) as the established response formula in the issue, README and derivation, made the Taylor convention explicit, and cited the prior local-density calculations. The contribution is evaluation on the specified benchmark. I added shape-balanced errors, repeated the simultaneous uncertainty calculation for the canonical control and tested sensitivity to the coefficient without changing it in the primary comparison.

[Review response](revision.md)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
