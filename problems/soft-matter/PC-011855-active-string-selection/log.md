# Research log for PC-11855

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I designed heading-dependent tumbles to preserve a conditioned run law and derived the capacity and neighboring exchange current. The finite enumeration checks the microscopic dynamics.

## Verification

Checked the gap and occupied-run reverse rates separately. Exact rational balance is also verified for all 1120 states at each of the four test settings. The thermodynamic result uses the tail argument.

## Scope

This construction answers the particle-model question in one spatial dimension. It uses sensing of contiguous runs, not a fixed finite sensing radius. It makes no claim that the phase boundary transfers to isotropic Brownian disks.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011855/)

- [Active phase separation](https://doi.org/10.1088/1361-6633/add278)
- [Zero-range condensation](https://arxiv.org/abs/cond-mat/0302079)

## Revision · 2027-01-01 06:00:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17765#issuecomment-8273396636)

Proved the heading-reversed path symmetry, including holding times, and separated the kinetic effect of tumbling from the stationary control parameter.

Stationary phase selection in two designed one-dimensional run-sensing particle systems. Persistence-driven selection in general active suspensions is unresolved.
