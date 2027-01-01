# PC-1235 · A transmission and spectral transition below dimension two in a planar random photonic tree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Lowering of the critical dimension below d = 2 for the optical Anderson transition in fractal disordered media](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

**Full solution**

Yes in an explicitly specified reciprocal coupled-resonator ensemble. For any volume dimension $3/2<d<2$, varying the radial roughness taper $0<\kappa<1/4$ gives an absolutely continuous band for $d+2\kappa>2$ and dense pure point spectrum in that band for $d+2\kappa<2$. The log inverse transmission grows as $\Theta(L^{2-d-2\kappa})$ on the localized side, as $\Theta(\log L)$ at equality and stays bounded on the extended side, at almost every frequency in the band. This is an existence result for correlated radial disorder with a tunable taper, not a universal critical dimension.

The answer uses the choice of ensemble permitted by the question. Disorder is radially correlated and nonstationary, with a geometry-dependent rms taper of the fine structure. Dimension is measured by volume growth with quadratic exit times. The lower endpoint is specific to this family and parameter range. No general threshold for stationary media, full Maxwell equations or isotropic multifractal dipole arrays is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

[1] Vynck et al., [Light in correlated disordered media](https://arxiv.org/abs/2106.13892), §VII on Lévy systems and disordered photonic networks.

[2] X. Huang, [earlier partial result on PC-1235](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352).

[3] J. Breuer, [Singular Continuous Spectrum for the Laplacian on Certain Sparse Trees](https://arxiv.org/abs/math/0604552), tree decomposition.

[4] Bourget, Moreno Flores and Taarabt, [One-dimensional Discrete Anderson Model in a Decaying Random Potential](https://arxiv.org/abs/2001.08131), including the Kiselev–Last–Simon mechanism.

[5] Last and Simon, [Eigenfunctions, transfer matrices, and absolutely continuous spectrum of one-dimensional Schrödinger operators](https://arxiv.org/abs/math-ph/9907023), half-line spectral criteria. See also B. Simon, [discussion of rank-one perturbations](https://arxiv.org/abs/2011.12335), discussion of spectral averaging.

## Prior work on this problem

[Huang #9352](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352) treats recurrence, scaling models and localization bounds. The network route is suggested by [1]. I use the tree decomposition of [3] and the decaying-noise approach of [4]. The additional construction and proof allow nondecaying random annular contrast, control its effect through the coordinate-change harmonics and prove both spectral phases and the transmission law in one family.
