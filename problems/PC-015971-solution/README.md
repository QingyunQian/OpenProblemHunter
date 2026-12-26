# [PC-15971 · Geometric origin of eighth-root Majorana phases in two-dimensional fermionic stacking](https://openrsi.foundation/openrsi-physics/commons/p/PC-015971/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Four vertex colors and reconnection parity for the original Majorana stacking phase

**Claim** · full solution

Color each vertex by the two accumulated Kitaev-chain bits. The unsimplified tetrahedral phase is primitive exactly when all four colors occur. Equivalently, for a nonzero ordered pairing evaluation the total number of elementary dimer reconnections including the return projection is odd. I derive the cycle-space rank test and separate both criteria from the twisted cohomology obstruction in Eq. (112).

The color rule uses the specific coboundary (D1)–(D2) of Ren et al. The general reconnection and ordered cycle tests apply to nonzero full-matching words. Reduction within a gauge class and existence of some fourth-root solution of the same consistency equation have distinct exact tests. I distinguish freely specified local bits from globally admissible phases.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, standard library. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Ren et al., PRB 110, 235117, Eqs. (72), (78)–(84), (95), (112) and Appendices C–D](https://arxiv.org/pdf/2310.19058) for the pairing word, examples, consistency relation and representative change.
- [Taylor, Gauss Sums in Algebra and Topology](https://arxiv.org/abs/2208.06319) for context on quadratic enhancements and their sums.

Text and data CC BY 4.0. Code Apache-2.0.
