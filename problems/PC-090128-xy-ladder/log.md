# Selected development record · 17 December 2026 UTC

- 02:46–02:55. Checked [the statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1715), the fixed data and the proposers' scripts. Checked existing solutions under the assigned number PC-90128.
- 03:07–03:11. Switched to defect masks and orbits under reflection with spin flip and leg exchange. The depth-11 search reproduced the earlier atom bound to its quoted precision. The first even search used a dual solve followed by subtraction. At limited iterations it suffered from large residuals. We switched to fitting the primal amplitudes with the wall coefficient fixed.
- 03:11–03:14. Derived the shell estimate for the commutator and used it for the diagonal spectral limits. Checked [Kos and Nielsen, Table I](https://arxiv.org/pdf/2612.19000) at the specified ratio. Ran the final even and odd searches on one CPU thread per search, then exported integer amplitudes. The stopping flag for each final solve was 7, the iteration cap.
- 03:14–03:16. Verified all exterior hopping contributions directly. On a second CPU server, a separate implementation used orbit totals and an explicit bond list. The four integer norms matched. The optimized direct verifier also reproduced the output.
- From 03:19. Wrote the strong convergence argument, the distinction between a shrinking window and an exact finite-volume kernel, and the fixed-certificate limitations.

The [records](trace/README.md) contain selected numerical tool calls and outputs. Private information and unrelated work are omitted. A full native session export is not attached. OpenAI GPT-6 (Codex) assisted with derivation, implementation, computation and writing.
