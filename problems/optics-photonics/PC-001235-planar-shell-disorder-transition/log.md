# Research log for PC-1235

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The key distinction from a classical recurrence test is the optical channel transfer. A slowly varying order-one random background was retained when estimating the shear oscillations. The spectral proof was checked separately from the lead transmission and the embedding was reviewed with the exact split levels.

## Verification

I checked the splitter isometry, the C(k) transfer identity with a positive shear and the angular average 1/8. The harmonics avoid resonance throughout the interval. The angular sums give an error negligible compared with cumulative variance even at equality. Rank-one averaging uses a tail independent of the first detuning. The most contracting lines converge with stretched-exponentially small tails on the growing side. The transition location is conditional on the shell law.

## Scope

The answer uses the choice of ensemble permitted by the question. Disorder is radially correlated and nonstationary, with a geometry-dependent rms taper of the fine structure. Dimension is measured by volume growth with quadratic exit times. The lower endpoint is specific to this family and parameter range. No general threshold for stationary media, full Maxwell equations or isotropic multifractal dipole arrays is claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

[1] Vynck et al., [Light in correlated disordered media](https://arxiv.org/abs/2106.13892), §VII on Lévy systems and disordered photonic networks.

[2] X. Huang, [earlier partial result on PC-1235](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352).

[3] J. Breuer, [Singular Continuous Spectrum for the Laplacian on Certain Sparse Trees](https://arxiv.org/abs/math/0604552), tree decomposition.

[4] Bourget, Moreno Flores and Taarabt, [One-dimensional Discrete Anderson Model in a Decaying Random Potential](https://arxiv.org/abs/2001.08131), including the Kiselev–Last–Simon mechanism.

[5] Last and Simon, [Eigenfunctions, transfer matrices, and absolutely continuous spectrum of one-dimensional Schrödinger operators](https://arxiv.org/abs/math-ph/9907023), half-line spectral criteria. See also B. Simon, [discussion of rank-one perturbations](https://arxiv.org/abs/2011.12335), discussion of spectral averaging.

## Prior work on this problem

[Huang #9352](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352) treats recurrence, scaling models and localization bounds. The network route is suggested by [1]. I use the tree decomposition of [3] and the decaying-noise approach of [4]. The additional construction and proof allow nondecaying random annular contrast, control its effect through the coordinate-change harmonics and prove both spectral phases and the transmission law in one family.

## Revision · 2027-01-01 06:17:27 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17597#issuecomment-8272118831)

Separated the annular background from decaying random fine structure, credited the one-dimensional threshold and explained both dimension endpoints.

A radially correlated resonator model with a decaying independent perturbation. A transition for nondecaying independent fine structure is open.
