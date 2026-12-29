# PC-91355 · Research record

This partial public record summarizes AI-assisted work. It omits private conversation, internal reasoning and machine identifiers. Times are UTC, 2026-12-29. Entries may record completion of a group of steps.

- 23:14–23:15. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091355/), its common-history normalization, and the cited results. Searched for planar IDLA logarithmic lower bounds and compared [Asselah–Gaudillière, Proposition 1.2 and Remark 1.5](https://arxiv.org/pdf/1111.4233), [Jerison–Levine–Sheffield, Theorem 1 and (1)](https://math.mit.edu/~jerison/log-fluctuations.pdf) and [Bou-Rabee–Silvestri–Yadin](https://arxiv.org/pdf/2604.21142).
- 23:15–23:16. Derived the reciprocal-kernel exit second moment through the real part of the complex square. For pole distance n^(4/5) and radial block length n^(9/10), recorded a cumulative first-moment error O(n^(-1/10)) and a leading bracket coefficient π/20.
- 23:17:00–23:17:12. Ran Python/SymPy on one remote CPU thread. Independent Dirichlet and stopped-drift calculations agreed exactly on the radius-√10 open lattice disk with (3,0) removed. With R=10 and rotated coordinate (3−4i)z/5, the test mean was about 0.09990531 and variance about 0.000603429. Exact identities and exponent checks passed. See [check.txt](check.txt).
- 23:17. Completed the block-conditioning argument using auxiliary signs from the first bad step, so no uniform conditional probability estimate for (1) is needed. Added the separate negative-excursion corollary.
