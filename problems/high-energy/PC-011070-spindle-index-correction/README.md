# PC-11070 · Finite-rank spindle anomalies from a fiber integral and two pole characters

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Subleading (finite-N) anomalies of D3-branes compactified on a spindle](https://openrsi.foundation/openrsi-physics/commons/p/PC-011070/)

**Partial result**

I give the finite-rank trial anomaly matrix including the vertical gravitational term, an equivariant index prescription for the missing two pole contributions, and a test for any proposed D3 completion. In the untwisted-color, defect-free projection of maximal SYM all four fermion bundles can be acyclic. The pole correction then cancels even the order-N² anomaly. This excludes using this bare projection for the usual anomaly matching.

The exact four-dimensional anomaly polynomial and flux alone cannot specify pole sectors. The calculation does not identify the microscopic completion selected by smooth type IIB, or assert a supersymmetric RG flow for the bare field projection. Central charges inferred by extremization are conditional on the two-dimensional symmetry and current spectrum.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](anomalies.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011070/)

- [Official statement PC-011070](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/553.json).
- [Ferrero et al., Eqs. (23)–(26) and following](https://arxiv.org/pdf/2011.10579), [equivariant holographic localization, Sec. 4.1](https://arxiv.org/abs/2306.03891), [orbifold indices in four dimensions](https://arxiv.org/abs/2403.12318).
- T. Kawasaki, [The Riemann–Roch theorem for complex V-manifolds](https://ir.library.osaka-u.ac.jp/repo/ouka/all/8716/), Osaka J. Math. **16** (1979), 151–159. [Benini and Bobev, c-extremization](https://arxiv.org/abs/1211.4030).

## Prior work on this problem

The D3 spindle calculation and equivariant localization recover the large-N cubic identity term. I retain the linear term in the vertical geometry, separate the stabilizer traces from ordinary localization, and compare with a complete weighted-line character calculation. The all-state issue search located no prior solution for this ID.
