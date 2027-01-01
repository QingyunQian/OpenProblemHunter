# Research log for PC-2766

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The closure specifies both the charge evolution law and the quasi-static convention. Separate time windows resolve the resonant transient and the much smaller remaining magnetic amplitude. A static-source control retains transverse inertia. The propagator expansion describes the higher-order velocity and axial feedback.

## Verification

The electric work cancels against current, fluid and axial work, with the remaining pressure term accounted for by Gauss and continuity. The helicity projections of the convective current have the same coefficient. The slow coordinate cancels both fast derivatives exactly. The crossover follows from comparing exponents 36 and 1. The auxiliary ODE calculation tests the generated second-order coefficient only. The all-orders argument takes the amplitude limit before the collision limit.

## Scope

Solution in an explicitly specified small-field limit of an inertial radiation-plasma closure. Saturation is the resolved maximum over the era. Long-wave transfer is by nonlinear generation and selective decay. The comparison tracks a charge pattern in the algebraic MHD closure, which has no independent longitudinal Maxwell mode. The calculation does not extrapolate to a universal turbulent cascade or to precision Standard Model transport.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

- [PC-002766 in official shard 138](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/138.json) and [earlier archive #6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550).
- [Charge-flow magnetic growth](https://arxiv.org/pdf/2607.22815) and [relativistic chiral MHD](https://arxiv.org/pdf/2607.22816) for the motivation and role of the longitudinal response. Equations (1) specify the closure used here.

## Prior work on this problem

The only earlier issue located, [#6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550), reports archived records. I give a separate analytic calculation with an energy identity, mode propagators, a matched quasi-static comparison and a bound resolving the persistent magnetic field below the transient error scale.
