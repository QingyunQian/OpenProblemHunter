# Research log for PC-7000

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The conditioned Gaussian stack follows the earlier approach. The new test fixes the spectrum, shows that the quadrupole can reverse on one rising wall, and evaluates the biased fit without a linearized parameter shift. A separate radial feature fixes the geometry.

## Verification

The top-hat weight has positive sign on both spectral components. The spherical Bessel values at 5π/2 and 3π have opposite quadrupole signs even after the bounded continuum perturbation. In the fit, both mapped endpoints stay inside the continuum, and the two linear angular factors must have the same slope. The true factor is squared because galaxies and selection each contribute one velocity factor.

## Scope

This is a controlled analytic sample with a structured spectrum and a stated estimator, not a survey calibration. The false shifts are for an uncorrected fit on the specified band. A feature outside the band removes the degeneracy in the correct model. Anisotropy is defined by the cross-correlation quadrupole. The result does not assign a global ellipsoid to a multiscale density profile.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

- [PC-007000 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior submission #15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) and its [pinned analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007000/submission/SOLUTION.md).
- [Correa et al., redshift-space void–galaxy correlations](https://arxiv.org/abs/2107.01314), [simulation-based void inference](https://arxiv.org/abs/2407.03221) and [the precision cosmology review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the observational context.

## Prior work on this problem

The earlier submission [#15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) develops a conditioned-field approach and discusses several sign changes. I use that linear selection mechanism. The additional results are a sign reversal within a strictly rising underdense interval and an exact perfect-fit false AP and growth inference, with a classification of the degeneracy for a family of band shapes.
