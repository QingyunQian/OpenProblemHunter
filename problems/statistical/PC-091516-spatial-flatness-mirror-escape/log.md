# Research log for PC-91516

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The odd-period torus supplies a winding circuit. A spatial flatness test relates efficient crossings to local escape. Applying the curve estimate down to each finer resolution yields a family of inequalities and the improved count of exceptional scales.

## Verification

The local test reads sites within 2r. A mesh segment of length L supplies order L/r disjoint tests. The weights for tied dyadic lengths are bounded by a geometric sum. The omitted resolutions s<10h cost a geometric sum of multiples of (h/L)^2. Multiplication of the successive scale inequalities produces the logarithm in (1).

## Scope

The spatial argument counts visited cells at all finer resolutions and uses the Jones–Okikiolu theorem on finite networks lifted from the torus. It allows decay of the escape probability to zero.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274)

[Proposal #15274](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274), [Brisbourne and Grenfell, Theorem B](https://hexagonmath.org/pdf/2612.06625v1), and [Kuang #16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092), [fixed proof](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91516/README.md) for the seam argument and local escape tests. The geometric input is the Jones–Okikiolu theorem, as recalled by [Krandel, Theorem 1.2](https://arxiv.org/pdf/2107.07017#page=3).

## Prior work on this problem

Feng-Yuan Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092) bounded the number of dyadic scales with $F\le M$ by $O(M^4\log^2(2M))$. The weighted estimate here reduces this to $O(M\log^3 M)$.
