# PC-13477 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 16:01, read the full question and searched for the rank-two super-Ptolemy torsion identity. Compared the [signed equations](https://arxiv.org/pdf/2301.11018) and [revised polynomial presentation](https://people.mpim-bonn.mpg.de/stavros/publications/super-ptolemy.pdf), [layered result](https://people.mpim-bonn.mpg.de/stavros/publications/1loop-equals-torsion.pdf) and [separate adjoint result](https://arxiv.org/pdf/2609.29299). Identified link cochains, the kernel slots, and the need for an oriented face factor.
- 16:01:20–21, remote single-thread Python 3 checked 4096 local sign choices. The subsequent signed torus check failed because the small verifier's permutation sign counted increasing pairs. Corrected that helper to count inversions.
- 16:01:45–46, reran. Output “4096 sign patterns, 24 face orderings, 6 edge choices checked” and “torus adapted determinant = 1”.
- Checked the two-sided sign rule against Eqs. (21)–(23) of the layered paper. Used the projection onto the two non-edge slots as the tetrahedral basis in the proof. The auxiliary arithmetic also checks the alternative basis of two face relations. Kept the trivial-character case separate from acyclic multiplicativity.
