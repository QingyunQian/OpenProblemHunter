# PC-10687 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- By 03:55:53, read the official question and source list from the refreshed Physics Commons snapshot at openrsi-physics commit 9a939646511fc1e993f8c30a4389fb831ac9b4bf. Searched for HRT Jacobi equations, SSA, shadow regions and extremal surface barriers. Checked arXiv:1904.08423, 1211.3494, 1312.3699 and 1803.03997. The cited Jacobi formalism supplies the interior equation. The separated boundary flux needs explicit normalization.
- By 03:59:30, obtained the corrected index form, the $d$ conormal coefficient from the $-1,d-1$ roots, and the trace bound $-a'/2-(d-2)a/r$ at an interior minimum. Wrote the nonlinear response and conformal counterexample. The first reference comparison used auxiliary cutoff Dirichlet values from the actual branch.
- Replaced this comparison by a scalar reference Poisson problem with an exhaustion argument and a local barrier. The reference term vanishes on same-ray tests.
- 04:01:01, remote CPU, Python 3, standard library, ran the supplied verify.py. Output was `PASS: indicial and conormal factors, plane kernel and trace barrier 119`. These are finite exact checks. Regularity, Green's identities and global exclusion of competitors depend on the written argument.
