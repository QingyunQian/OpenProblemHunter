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
