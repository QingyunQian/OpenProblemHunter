# PC-90824 · No projector derivatives in the PAL source and a nonzero high-damping bias with a rotating projector

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantitative finite-stepsize bias and optimal subspace-selection bounds for position-adaptive Langevin dynamics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90824)

**Partial result**. Part 1 at the invariant expansion in the question. Part 2 for a nonconstant family, including a bounded observable with strictly positive limiting coefficient. Also a general growth bound for energy-domain correctors. The general limit and the specified 2D limit remain open.

At order two all derivatives of the projector in the forcing cancel. Removing a centered quadratic leaves a friction-independent third Hermite source. A rotating rank-one projector in dimension three gives a residual configurational error whose first variation is a strictly positive integral even at infinite directional damping.

This identifies the coefficient within the assumed weak expansion. It does not prove the expansion uniformly in directional damping. The numerical check uses the specified 2D benchmark only for the local source. The explicit nonzero example is a different admissible potential and projector.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
