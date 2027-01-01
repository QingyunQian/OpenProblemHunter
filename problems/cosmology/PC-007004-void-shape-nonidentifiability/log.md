# Research log for PC-7004

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The catalogue construction isolates a fourth-order occupation parameter. Compare it to the assumptions of the variance proposal, which provides a separate prediction under a particular sampling model. The two claims have different domains.

## Verification

The uniform sign constraint leaves any three signs independent. Centroid subtraction yields the rank-one term in Q. Two negative signs give squared displacement factor 16/3, and one gives 4. The two CDFs differ by 3/4 between the last two support points. A small continuous positional scatter preserves the gap. The counterexample keeps the matter data and finder fixed.

## Scope

This is a negative result for the requested sample-independent determination and a constructive prediction with additional inputs. The counterexample uses an explicit spherical underdensity finder and stochastic tracer occupation. It does not refute a successful empirical fit in any specific VIDE sample, assign numerical ratios to those samples, or exclude useful calibrated models with additional assumptions on tracer statistics.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

- [PC-007004 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior variance-matching proposal #15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073).
- [Sutter et al., Sec. 4.2](https://arxiv.org/pdf/1309.5087) for the inertia convention and empirical scale ratio, and the [precision cosmology with voids review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the real-space shape question.
- [Previous variance model](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007004/submission/SOLUTION.md).

## Prior work on this problem

The earlier submission [#15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073) uses a variance-matching model including sampling, watershed and tensor-convention effects. The issue here is identifiability of a universal mapping even with more information than density and conventional bias. I give an exact pair of catalogues and a missing fourth-order parameter. Their conditional lower-order statistics, including radial moments, agree.

## Revision · 2027-01-01 06:22:48 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17384#issuecomment-8271570002)

Separated failure of universal CDF prediction from the open problem of determining a smoothing parameter where the dynamical template fits.

A partial obstruction for unrestricted artificial occupations around prescribed finder test centres. Calibration of a tidal smoothing ratio for well-fitted catalogues is open.
