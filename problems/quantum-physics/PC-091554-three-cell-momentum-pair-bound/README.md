# PC-91554 · A momentum-pair speed limit raises the three-cell shift penalty to 1/40000

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can opposite three-cell translations of two orbitals beat four coherent exchanges?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/)

**Partial result**

I prove $T_3\ge 3\pi/2+1/40000$ for arbitrary measurable drives. This increases the previous certified penalty by a factor of 250. The target is imposed exactly on the full Bloch circle.

The exact value and the possibility of beating four exchanges remain open. The proof uses the continuum of momenta in the speed limit, even though an intermediate leakage estimate uses only eight of them.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](endwindows.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058)

[1] [Zhang and Cui, proposal and problem discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058), for the shift model and previous bounds.

[2] [Qian, pinned proof for #15845](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-physics/PC-091554-opposite-shift-explicit-gap/submission/solution.md), for the cut estimate and determinant identity.

[3] [Kuang, pinned proof for #15926](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91554/README.md), for symmetry of the leakage estimates and the earlier two-sided arc bound.

[4] J. Antezana, G. Larotonda and A. Varela, [Short paths for symmetric norms in the unitary group](https://arxiv.org/abs/1001.0263), background on unitary path lengths. The finite-dimensional inequality needed here is proved in Section 1.

## Prior work on this problem

Zhang and Cui [#14058](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) give strictness. The explicit penalties in [#15845](https://github.com/OpenRSI-Foundation/physics-commons/issues/15845) and [#15926](https://github.com/OpenRSI-Foundation/physics-commons/issues/15926) are $10^{-11}$ and $10^{-7}$. I use the cut and endpoint determinant methods of those proofs. The new ingredient is a speed limit averaged over momentum pairs, together with a gauge for estimating their parity at each end. [Review #16879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16879) concerns the original bound in #15845.
