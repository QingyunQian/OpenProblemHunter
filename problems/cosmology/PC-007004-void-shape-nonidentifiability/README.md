# PC-7004 · Equal density, bias and three-point tracer laws can give different void ellipticity distributions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What sets the Lagrangian smoothing scale that predicts galaxy-void ellipticities?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

**Full solution**

There is no universal smoothing ratio determined by number density, bias and void definition. I construct two real-space samples with identical conditional tracer statistics through order three, identical void selections, radii, occupancies and underlying tidal fields at every smoothing scale, but different inertia ellipticity laws. Their exact distributions identify an additional four-tracer statistic. The separation persists under continuous position scatter and for arbitrarily large occupancies.

This is a negative result for the requested sample-independent determination and a constructive prediction with additional inputs. The counterexample uses an explicit spherical underdensity finder and stochastic tracer occupation. It does not refute a successful empirical fit in any specific VIDE sample, assign numerical ratios to those samples, or exclude useful calibrated models with additional assumptions on tracer statistics.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

- [PC-007004 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior variance-matching proposal #15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073).
- [Sutter et al., Sec. 4.2](https://arxiv.org/pdf/1309.5087) for the inertia convention and empirical scale ratio, and the [precision cosmology with voids review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the real-space shape question.
- [Previous variance model](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007004/submission/SOLUTION.md).

## Prior work on this problem

The earlier submission [#15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073) uses a variance-matching model including sampling, watershed and tensor-convention effects. The issue here is identifiability of a universal mapping even with more information than density and conventional bias. I give an exact pair of catalogues and a missing fourth-order parameter. Their conditional lower-order statistics, including radial moments, agree.
