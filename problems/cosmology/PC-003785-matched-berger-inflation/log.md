# Research log for PC-3785

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The comparison holds the whole compact disturbance fixed while replacing its distant extension. The curvature constraint is balanced first by Cotton–York shear and scalar velocity, then by a radial mass equation in the field collar. A strict causal margin protects the homogeneous computation of both threshold crossings.

## Verification

Checked the expanding-sign momentum constraint on the scalar ramp and the mass equation with the radial inverse metric factor. At the smallest initial H the maximal ramp drop is 0.0175 H₀, leaving H_b above 1.03 H₀. At zero anisotropy the scalar velocity is positive even after the finite 60-fold interval. The reparameterized exit has a simple root and the round causal integral is strictly below π/4. The threshold transfers to an entire small congruence of central geodesics in both geometries. None of these arguments asserts a global threshold for an arbitrary profile.

## Scope

This answers the matched-data question for the stated family and region. The threshold is local in the two control parameters and given by a quadrature and a regular finite-dimensional initial value problem. The result uses causal isolation, a small nonzero anisotropy and a sufficiently narrow smooth end of the plateau. It does not predict the bias for generic small lumps reached by their periodic images or for a whole-slice volume statistic.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

- [PC-3785](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/) and the finite-resolution matched-profile comparisons in [#8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440). The result here gives exact threshold equality in a different family with a high-curvature domain of dependence.
- [Brady, Baumgarte and Clough](https://arxiv.org/abs/2607.06441v1) for the spherical asymptotically flat setting and the possible periodic bias. [Restrictions on Initial Conditions in Cosmological Scenarios](https://arxiv.org/abs/2509.26470) for the constraint issue.
- [Gourgoulhon, 3+1 Formalism and Bases of Numerical Relativity](https://people-lux.obspm.fr/gourgoulhon/pdf/form3p1.pdf), chapter 6, for the local transverse traceless Cotton–York construction.

## Prior work on this problem

[Earlier numerical comparison #8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440) has an accepted zero-momentum flat-versus-expanding result. Here the comparison is directly between periodic and nonperiodic expanding data, with nonzero momentum and shear. For a different explicit matched family the two threshold shifts and the causal past of the successful region follow analytically. The proposed broader numerical comparisons in that issue are not assumed.
