# PC-7216 · An impulse-response index and a pair-driven winding reversal in nonlinear optical lattices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7216) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For an exact complex impulse response with a spectral point gap I obtain integer labels in 1D and integer pairs in 2D, with a mode-imbalance formula for a straight edge. A pumped interacting oscillator realization attains all labels. Varying pair hopping at fixed one-particle drift reverses a winding.

This addresses the response version of the classification. I give the quadratic reduction with an explicit sampling-time bound, a half-space index, and a controlled example in which the two-particle sector changes the measured topology.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Completeness applies to response symbols. Physical Lindblad path classification remains outside the result. The protected gap belongs to the specified response. The example breaks physical photon rotations but has a dressed symmetry.

## Sources

[Optical setting](https://arxiv.org/abs/2411.06495), [many-body topology](https://arxiv.org/abs/2202.02548), [related Toeplitz analysis](https://arxiv.org/abs/2602.13916). The complex point-gap and Toeplitz index theorems are standard. The new application is to the interacting pulse protocol with an explicit pair-induced transition.
