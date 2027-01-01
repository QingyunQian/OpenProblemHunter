# PC-2766 · A damped charge-flow magnetic maximum and delayed long-wave transfer in chiral plasma

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear chiral magnetic evolution with charge damping in the radiation era](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

**Full solution**

For a specified radiation-era weak-field experiment the longitudinally dynamical to quasi-static ratio of peak generated magnetic powers is asymptotic to g²/e², with g the collision rate in plasma units and e Euler's number. The persistent generated amplitudes are suppressed by g⁴. The dynamical spectrum returns to seed dominance before migrating to the lowest shell after a logarithmic resistive delay. A matched transverse-inertia control identifies the lost longitudinal impulse.

Solution in an explicitly specified small-field limit of an inertial radiation-plasma closure. Saturation is the resolved maximum over the era. Long-wave transfer is by nonlinear generation and selective decay. The comparison tracks a charge pattern in the algebraic MHD closure, which has no independent longitudinal Maxwell mode. The calculation does not extrapolate to a universal turbulent cascade or to precision Standard Model transport.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](transient.cpp).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

- [PC-002766 in official shard 138](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/138.json) and [earlier archive #6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550).
- [Charge-flow magnetic growth](https://arxiv.org/pdf/2607.22815) and [relativistic chiral MHD](https://arxiv.org/pdf/2607.22816) for the motivation and role of the longitudinal response. Equations (1) specify the closure used here.

## Prior work on this problem

The only earlier issue located, [#6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550), reports archived records. I give a separate analytic calculation with an energy identity, mode propagators, a matched quasi-static comparison and a bound resolving the persistent magnetic field below the transient error scale.
