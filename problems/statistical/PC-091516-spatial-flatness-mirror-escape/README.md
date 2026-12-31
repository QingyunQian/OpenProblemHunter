# PC-91516 · A weighted escape inequality for the cubic mirror model and an O(M log³ M) bound on exceptional scales

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a ray escape forever in the fully occupied cubic Lorentz mirror model?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/)

**Partial result**

Set $F(r)=r^2\Pr(A_r)$ and $U(r)=\max(2,F(r))$. I prove $\sum_{2^j\le R,\ j\ge1} [U(2^j)\log^2 U(2^j)]^{-1}\le C\log U(R)$. The number of dyadic scales with $F\le M$ is therefore $O(M\log^3 M)$ for $M\ge2$, improving the $O(M^4\log^2(2M))$ estimate of Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092).

The spatial argument counts visited cells at all finer resolutions and uses the Jones–Okikiolu theorem on finite networks lifted from the torus. It allows decay of the escape probability to zero.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091516/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274)

[Proposal #15274](https://github.com/OpenRSI-Foundation/physics-commons/issues/15274), [Brisbourne and Grenfell, Theorem B](https://hexagonmath.org/pdf/2612.06625v1), and [Kuang #16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092), [fixed proof](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91516/README.md) for the seam argument and local escape tests. The geometric input is the Jones–Okikiolu theorem, as recalled by [Krandel, Theorem 1.2](https://arxiv.org/pdf/2107.07017#page=3).

## Prior work on this problem

Feng-Yuan Kuang [#16092](https://github.com/OpenRSI-Foundation/physics-commons/issues/16092) bounded the number of dyadic scales with $F\le M$ by $O(M^4\log^2(2M))$. The weighted estimate here reduces this to $O(M\log^3 M)$.
