# Research log for PC-11070

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The top-degree polynomial was integrated before separating the stabilizer traces. Review corrected the two powers in the mixed and rotation coefficients. The direct cyclic sums give a separate test of the sign of the tangent and spin weights.

## Verification

The first expansion in the archived input had the B terms one power too low. In the final formula x z² j² and z³ j³/2 are each divided by j, hence the powers of z are two and three. Independent rational substitution checks both coefficients and the pure cubic extremum. Character sums at both poles cancel the identity part separately for each charge in the acyclic examples.

## Scope

The exact four-dimensional anomaly polynomial and flux alone cannot specify pole sectors. The calculation does not identify the microscopic completion selected by smooth type IIB, or assert a supersymmetric RG flow for the bare field projection. Central charges inferred by extremization are conditional on the two-dimensional symmetry and current spectrum.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011070/)

- [Official statement PC-011070](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/553.json).
- [Ferrero et al., Eqs. (23)–(26) and following](https://arxiv.org/pdf/2011.10579), [equivariant holographic localization, Sec. 4.1](https://arxiv.org/abs/2306.03891), [orbifold indices in four dimensions](https://arxiv.org/abs/2403.12318).
- T. Kawasaki, [The Riemann–Roch theorem for complex V-manifolds](https://ir.library.osaka-u.ac.jp/repo/ouka/all/8716/), Osaka J. Math. **16** (1979), 151–159. [Benini and Bobev, c-extremization](https://arxiv.org/abs/1211.4030).

## Prior work on this problem

The D3 spindle calculation and equivariant localization recover the large-N cubic identity term. I retain the linear term in the vertical geometry, separate the stabilizer traces from ordinary localization, and compare with a complete weighted-line character calculation. The all-state issue search located no prior solution for this ID.
