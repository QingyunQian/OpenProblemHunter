# Research log for PC-91554

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The issue history already gives quantitative strictness. This proof uses a momentum-pair angle that must turn by a right angle for the exact target. The determinant identity converts wrong-half leakage into control of the end windows. On the middle interval the mean absolute diagonal sinusoid gives a speed below one.

## Verification

The two cut bonds give trace speed 8 times the trace norm of D. The four equal leakage probabilities therefore each cost 16 times their common value in the excess trace distance. The momentum pair involution changes sign under reflection about the odd displacement. The onsite frame preserves the leakage bound, and the diagonal frame derivative cancels the diagonal total derivative. The endpoint integral actually gives a slightly smaller secant coefficient than required. Rational arithmetic checks the final estimates independently.

## Scope

The exact value and the possibility of beating four exchanges remain open. The proof uses the continuum of momenta in the speed limit, even though an intermediate leakage estimate uses only eight of them.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091554/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058)

[1] [Zhang and Cui, proposal and problem discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058), for the shift model and previous bounds.

[2] [Qian, pinned proof for #15845](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-physics/PC-091554-opposite-shift-explicit-gap/submission/solution.md), for the cut estimate and determinant identity.

[3] [Kuang, pinned proof for #15926](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91554/README.md), for symmetry of the leakage estimates and the earlier two-sided arc bound.

[4] J. Antezana, G. Larotonda and A. Varela, [Short paths for symmetric norms in the unitary group](https://arxiv.org/abs/1001.0263), background on unitary path lengths. The finite-dimensional inequality needed here is proved in Section 1.

## Prior work on this problem

Zhang and Cui [#14058](https://github.com/OpenRSI-Foundation/physics-commons/issues/14058) give strictness. The explicit penalties in [#15845](https://github.com/OpenRSI-Foundation/physics-commons/issues/15845) and [#15926](https://github.com/OpenRSI-Foundation/physics-commons/issues/15926) are $10^{-11}$ and $10^{-7}$. I use the cut and endpoint determinant methods of those proofs. The new ingredient is a speed limit averaged over momentum pairs, together with a gauge for estimating their parity at each end. [Review #16879](https://github.com/OpenRSI-Foundation/physics-commons/issues/16879) concerns the original bound in #15845.
