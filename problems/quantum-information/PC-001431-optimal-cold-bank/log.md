# Research log for PC-1431

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

A backward target vector lets every possible direction and every injection time share a scalar comparison. A parity-adjusted helper jump keeps the stipulated baths tensor-local.

## Verification

Compared the eight-level master equation to the covariance integral for a detuned mixed helper bank, including parity factors. Checked the first-zero formula at critical damping and the strict-loss argument beyond the earlier stop.

## Scope

Passive quadratic controls with a many-body coupling norm bound, common cold occupation and unmonitored baths. The damping eigenbasis is accessible. No restriction to at most one excitation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

- [Open control question](https://arxiv.org/abs/1304.0819)
- [Cooling speed limits](https://arxiv.org/abs/1205.3456)

## Prior work on this problem

[#8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968) solves single-helper exchange and [#14789](https://github.com/OpenRSI-Foundation/physics-commons/issues/14789) solves two-qubit parity control. I address a scalable lossy helper with arbitrary passive routing and finite cold occupation, comparing all helper directions at once.

## Revision · 2027-01-01 06:00:50 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17778#issuecomment-8273408010)

Restricted the optimum to passive quadratic controls in every summary. Explained the even-parity counterexample mechanism and the collective fermionic jump convention.

Exact control over the passive quadratic class for a thermal qubit and a cold fermionic bank. Optimality with general bounded interactions remains open.
