# PC-13763 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 03:26–03:30

Checked the official problem record, contributions and all GitHub issue states. Search for "PC-13763" returned [1,[2970,"[Challenge] PC-13763: The extra zero-mode projection changes the PXP defect state in Appendix F"]]. Read the challenge with gh api. Current statement separates Xi from Psi. The projection is global. A proof needs to control the new vector even though it no longer looks like a sum of local insertions.

## 2026-12-22 03:30:42 UTC

Read Lin, Chandran and Motrunich, Appendix F (search "defect"), and arXiv:2503.16327, §VIII, including discussion of higher defect manifolds. Checked arXiv:1810.07006 on momentum MPS tangent vectors and arXiv:0712.3318 for locality background. Draft: project each interval onto the four-dimensional open-boundary seed span. Two widely separated failures annihilate every one-insertion vector. The time-evolved failure projector kills the seed exactly, and truncation plus a uniform Schmidt lower bound controls it on the entire enlarged local span. Compare the projected and original vectors by their conserved fidelity.

Energy check: use successive left gauge fixing for a fixed block and a fixed commensurate momentum. Either the gauged tensor vanishes exactly or its momentum sum has squared norm asymptotic to a positive constant times L. Apply to an annihilating polynomial of the deleted energies, then use Cauchy–Schwarz and higher fixed moments. Spectral check: resolve degeneracies using the actual spectral projection of the initial vector. A positive sinc-squared time window gives a finite-band off-diagonal diagnostic with contamination bounds.
