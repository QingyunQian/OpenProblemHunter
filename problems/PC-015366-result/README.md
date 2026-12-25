# PC-15366 · Sharp Gaussian reduction for multimode quadrature entropies by conditional entropy drift

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Commutator-determinant entropic uncertainty bound for several quadratures (Hertz-Cerf Conjecture 2)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15366)

**Partial result**. The determinant conjecture for arbitrary nonsingular commutator matrix and all states with finite unit-bin Shannon entropy in each measured coordinate. This includes every finite-energy state and allows infinite second moments. No commutation partition is required.

In this class the exact infimum equals the symplectic pure-Gaussian infimum, which implies the proposed determinant bound. The proof treats general frames by a coercive regularization, including nonattainment of the Gaussian optimization.

I do not assume that finite differential entropy implies finite entropy after binning. The unrestricted tail case is left open. A non-pairing two-mode frame and conditional Fisher bound are checked in the supplement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.


## Revision of 25 December 2026

The supplement gives an exact nonnegative drift remainder, a descent direction for balancing and an infinite-log-moment family within the proven class.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
