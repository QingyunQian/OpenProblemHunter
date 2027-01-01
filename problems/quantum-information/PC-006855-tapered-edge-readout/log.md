# Research log for PC-6855

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I switched from a uniform inverse to a sequence of approximate inverses whose norm can grow. The last coordinate implements the physical zero-frequency boundary condition.

## Verification

Checked the two parities of the last coordinate and the sign of the ancilla self-energy. Direct recurrences for 1 through 128 spins verify the taper residual across three couplings.

## Scope

Readout time is drawn uniformly in a specified finite interval before each run. This is a certificate for the time-sampled estimate. It does not warrant reading at the right endpoint alone. No fast-ancilla limit is needed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

- [Analog simulator accuracy](https://doi.org/10.1103/physrevx.15.021017)
- [Related open-system simulation work](https://arxiv.org/abs/2601.06256)

## Prior work on this problem

[#6462](https://github.com/OpenRSI-Foundation/physics-commons/issues/6462) assumes a bounded local inverse. [#10497](https://github.com/OpenRSI-Foundation/physics-commons/issues/10497) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16960) study exchange/reset obstructions. In this example the exact inverse diverges even in operator norm. The certificate works on the physical expanded simulator by truncating the zero-frequency response.

## Revision · 2027-01-01 06:04:50 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17769#issuecomment-8273400005)

Extended the certificate from the uniform example to a bounded-transfer family, proved the inverse and relaxation obstructions and the physical-ancilla rate, and corrected the account of #6462.

A sufficient structural condition for uniform time-sampled estimation in a class without uniform pointwise relaxation. The condition uses bounded zero-energy transfer products, not a uniform dissipative gap.
