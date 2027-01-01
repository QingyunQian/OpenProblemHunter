# Research log for PC-3785

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The comparison holds the whole compact disturbance fixed while replacing its distant extension. The curvature constraint is balanced first by Cotton–York shear and scalar velocity, then by a radial mass equation in the field collar. A strict causal margin protects the homogeneous computation of both threshold crossings. The comparison leaves open the effect of contact with the collar or periodic exterior. The result is partial.

## Verification

Checked the expanding-sign momentum constraint on the scalar ramp and the mass equation with the radial inverse metric factor. At the smallest initial H the maximal ramp drop is 0.0175 H₀, leaving H_b above 1.03 H₀. At zero anisotropy the scalar velocity is positive even after the finite 60-fold interval. The reparameterized exit has a simple root and the round causal integral is strictly below π/4. The threshold transfers to an entire small congruence of central geodesics in both geometries. None of these arguments asserts a global threshold for an arbitrary profile. The compact cell including the compensating collar agrees in both constructions. At fixed curvature the homogeneous equations have no cap angle dependence up to the causally protected exit. Equation (5) therefore describes a curvature threshold only when amplitude is held fixed.

## Scope

The data coincide on an entire cell including the compensating region. The measured ball remains causally isolated even from this region. The result leaves open a size threshold at fixed curvature and the boundary bias once the exterior can influence inflation. It uses small nonzero anisotropy and a sufficiently narrow smooth end of the plateau.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

- [PC-3785](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/) and the finite-resolution matched-profile comparisons in [#8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440). The result here gives exact threshold equality in a different family with a high-curvature domain of dependence.
- [Brady, Baumgarte and Clough](https://arxiv.org/abs/2607.06441v1) for the spherical asymptotically flat setting and the possible periodic bias. [Restrictions on Initial Conditions in Cosmological Scenarios](https://arxiv.org/abs/2509.26470) for the constraint issue.
- [Gourgoulhon, 3+1 Formalism and Bases of Numerical Relativity](https://people-lux.obspm.fr/gourgoulhon/pdf/form3p1.pdf), chapter 6, for the local transverse traceless Cotton–York construction.

## Prior work on this problem

[Earlier numerical comparison #8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440) has an accepted zero-momentum flat-versus-expanding result. Here the comparison is directly between periodic and nonperiodic expanding data, with nonzero momentum and shear. For a different explicit matched family the agreement of the local amplitude and curvature thresholds and the causal past of the successful region follow analytically. The proposed broader numerical comparisons in that issue are not assumed.
