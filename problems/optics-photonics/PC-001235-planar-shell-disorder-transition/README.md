# PC-1235 · Spectral and transmission regimes with shell-correlated, decaying radial roughness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Lowering of the critical dimension below d = 2 for the optical Anderson transition in fractal disordered media](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

**Partial result**

In this shell-correlated network, independent fine structure decays as n raised to −(κ+(d−1)/2). The dividing line d+2κ=2 is the classical exponent-1/2 threshold for one-dimensional decaying noise. I control the additional nondecaying annular background and the transmission scaling in this model. The endpoint 3/2 depends on the chosen κ range.

The answer uses the choice of ensemble permitted by the question. Disorder is radially correlated and nonstationary, with a geometry-dependent rms taper of the fine structure. Dimension is measured by volume growth with quadratic exit times. The lower endpoint is specific to this family and parameter range. No general threshold for stationary media, full Maxwell equations or isotropic multifractal dipole arrays is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

- [Kiselev, Last and Simon, Modified Prüfer and EFGP transforms and the spectral analysis of one-dimensional Schrödinger operators, §8, Theorems 8.1–8.2](https://services.math.duke.edu/~kiselev/kls.pdf)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

[1] Vynck et al., [Light in correlated disordered media](https://arxiv.org/abs/2106.13892), §VII on Lévy systems and disordered photonic networks.

[2] X. Huang, [earlier partial result on PC-1235](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352).

[3] J. Breuer, [Singular Continuous Spectrum for the Laplacian on Certain Sparse Trees](https://arxiv.org/abs/math/0604552), tree decomposition.

[4] Bourget, Moreno Flores and Taarabt, [One-dimensional Discrete Anderson Model in a Decaying Random Potential](https://arxiv.org/abs/2001.08131), including the Kiselev–Last–Simon mechanism.

[5] Last and Simon, [Eigenfunctions, transfer matrices, and absolutely continuous spectrum of one-dimensional Schrödinger operators](https://arxiv.org/abs/math-ph/9907023), half-line spectral criteria. See also B. Simon, [discussion of rank-one perturbations](https://arxiv.org/abs/2011.12335), discussion of spectral averaging.

## Prior work on this problem

[Huang #9352](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352) treats recurrence, scaling models and localization bounds. The network route is suggested by [1]. I use the tree decomposition of [3] and the decaying-noise approach of [4]. The additional construction and proof allow nondecaying random annular contrast, control its effect through the coordinate-change harmonics and prove both spectral phases and the transmission law in one family.
