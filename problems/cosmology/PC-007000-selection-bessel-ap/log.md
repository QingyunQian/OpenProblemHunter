# Research log for PC-7000

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The conditioned Gaussian stack follows the earlier approach. The new test fixes the spectrum, shows that the quadrupole can reverse on one rising wall, and evaluates the biased fit without a linearized parameter shift. The observed window identifies the geometry on the fitting band.

## Verification

The top-hat weight has positive sign on both spectral components. The spherical Bessel values at 5π/2 and 3π have opposite quadrupole signs even after the bounded continuum perturbation. The observed top hat is fixed. The radial log slope of W is strictly decreasing on the mapped interval. This identifies q even on the band alone. The one-factor shape projection uses the ratio of the sixth and fourth angular moments, 5/7. A simultaneous fit cannot have zero residual with this window.

## Scope

The calculations now use observed smoothing at all trial geometries.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007000/)

- [PC-007000 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior submission #15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) and its [pinned analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007000/submission/SOLUTION.md).
- [Correa et al., redshift-space void–galaxy correlations](https://arxiv.org/abs/2107.01314), [simulation-based void inference](https://arxiv.org/abs/2407.03221) and [the precision cosmology review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the observational context.

## Prior work on this problem

The earlier submission [#15065](https://github.com/OpenRSI-Foundation/physics-commons/issues/15065) develops a conditioned-field approach and discusses several sign changes. I use that linear selection mechanism. The additional results are a sign reversal within a strictly rising underdense interval and an exact perfect-fit false AP and growth inference, with a classification of the degeneracy for a family of band shapes.

## Revision · 2027-01-01 06:33:33 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17385#issuecomment-8271570848)

Kept the observed smoothing fixed and remapped only the underlying field. Proved radial identifiability and the impossibility of an exact one-factor fit. Replaced the biased perfect-fit claim by exact shifts for a specified two-stage estimator and checked the joint-fit derivative.

Whole problem for the specified finder, spectrum and two-stage shape estimator.
