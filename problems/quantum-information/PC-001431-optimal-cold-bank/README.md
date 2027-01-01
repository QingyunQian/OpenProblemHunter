# PC-1431 · Optimal passive cooling with a damped fermionic helper bank

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal coherent feedback protocols in the good-control regime with a damped auxiliary](https://openrsi.foundation/openrsi-physics/commons/p/PC-001431/)

**Partial result**

Among excitation-preserving quadratic controls, the ground-state optimum for a thermal qubit and an arbitrary finite fermionic helper bank depends on the helper damping matrix only through its smallest eigenvalue. Resonant exchange with a least-damped mode attains it. For multiple modes the helper jumps contain collective parity strings. Independently damped qubit banks and oscillators are outside this theorem.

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
