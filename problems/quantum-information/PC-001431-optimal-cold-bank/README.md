# PC-1431 · Optimal finite-time cooling with an arbitrarily routed multimode auxiliary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal coherent feedback protocols in the good-control regime with a damped auxiliary](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

**Full solution**

For a thermal qubit exchanging excitations with a cold bank of arbitrary finite size, the optimum depends on the entire auxiliary damping matrix only through its smallest eigenvalue. Arbitrary passive mixing, detunings and adaptive-in-time routing cannot improve a fixed resonant pulse into one least-damped mode. I give the optimum and stopping rule including a nonzero cold occupation.

Passive quadratic controls with a many-body coupling norm bound, common cold occupation and unmonitored baths. The damping eigenbasis is accessible. No restriction to at most one excitation.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](cold_bank.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

- [Open control question](https://arxiv.org/abs/1304.0819)
- [Cooling speed limits](https://arxiv.org/abs/1205.3456)

## Prior work on this problem

[#8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968) solves single-helper exchange and [#14789](https://github.com/OpenRSI-Foundation/physics-commons/issues/14789) solves two-qubit parity control. I address a scalable lossy helper with arbitrary passive routing and finite cold occupation, comparing all helper directions at once.
