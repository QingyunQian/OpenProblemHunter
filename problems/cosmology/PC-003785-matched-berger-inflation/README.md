# PC-3785 · Identical 60-fold thresholds from matched periodic and isolated anisotropic inflationary caps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do periodic boundaries bias simulations of inflation from strongly inhomogeneous data?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

**Partial result**

For a specified smooth plateau with an exit, I construct a two-parameter family of exact Einstein–scalar data on a torus and on an asymptotically expanding homogeneous slice. The matched high-curvature cap is nonspherical and has nonzero shear. Its central volume reaches 60 accelerated e-folds across a local amplitude and curvature threshold. The two thresholds agree by finite propagation speed. The entire initial causal past of that inflating volume lies in the positive-curvature cap, while the homogeneous exterior by itself fails to inflate for even one e-fold.

The data coincide on an entire cell including the compensating region. The measured ball remains causally isolated even from this region. The result leaves open a size threshold at fixed curvature and the boundary bias once the exterior can influence inflation. It uses small nonzero anisotropy and a sufficiently narrow smooth end of the plateau.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

- [PC-3785](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/) and the finite-resolution matched-profile comparisons in [#8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440). The result here gives exact threshold equality in a different family with a high-curvature domain of dependence.
- [Brady, Baumgarte and Clough](https://arxiv.org/abs/2607.06441v1) for the spherical asymptotically flat setting and the possible periodic bias. [Restrictions on Initial Conditions in Cosmological Scenarios](https://arxiv.org/abs/2509.26470) for the constraint issue.
- [Gourgoulhon, 3+1 Formalism and Bases of Numerical Relativity](https://people-lux.obspm.fr/gourgoulhon/pdf/form3p1.pdf), chapter 6, for the local transverse traceless Cotton–York construction.

## Prior work on this problem

[Earlier numerical comparison #8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440) has an accepted zero-momentum flat-versus-expanding result. Here the comparison is directly between periodic and nonperiodic expanding data, with nonzero momentum and shear. For a different explicit matched family the agreement of the local amplitude and curvature thresholds and the causal past of the successful region follow analytically. The proposed broader numerical comparisons in that issue are not assumed.
