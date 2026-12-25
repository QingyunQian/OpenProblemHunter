# PC-15755 · Sharp free-flight orders for incipient horizons of arbitrary codimension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Free-flight tail of a periodic Lorentz gas whose maximal horizons are incipient but not principal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15755)

**Full solution**. The power and possible logarithm under the usual smooth positive-curvature assumptions, and the question of universality under strict convexity alone. No leading constant is claimed.

Write $`m=d_H`$ and $`p=d-m`$. For $`m\ge2`$ and positive curvature the order is $`t^{-p-1}`$ if $`m-1<4p`$, $`t^{-p-1}\log t`$ at equality and $`t^{-p-4p/(m-1)}`$ above it. These are upper bounds for smooth strictly convex scatterers. Strict convexity alone cannot specify a common order in general. I construct smooth periodic examples with identical dimensions but different orders. For $`m=1`$ the tail is eventually zero.

The result determines orders up to positive constants. The universal upper estimate assumes bounded second-order contact from the interior as for compact smooth scatterers. The two-sided formula needs a quadratic lower contact bound only at the finitely many maximal contacts. There is no claim of a single equivalent for arbitrary degenerate shapes.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
