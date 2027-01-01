# PC-1434 · A cell criterion for noncommuting pulse libraries and an exact comparison order at equal reach

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Characterization of easy open-loop quantum control objectives and Hamiltonian dependence](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

**Partial result**

Within independent SU(2) blocks controlled by address masks of polynomial cell growth, robust polylogarithmic descriptions are characterized by approximate constancy on a short joint partition. Four real sums per cell suffice for transfers. The single-mask comparison criterion extends to overlapping masks and noncommuting rotations.

The structural hypotheses specify the control model. The result concerns description length with explicitly addressed pulses and a rounding margin. It makes no efficient classical search claim and imposes no commutativity within a spin block.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

- [Open-loop control question](https://arxiv.org/abs/1304.0819)
- [Control decomposition background](https://arxiv.org/abs/2104.00728)

## Prior work on this problem

[#3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) gives library separations, [#5515](https://github.com/OpenRSI-Foundation/physics-commons/issues/5515) treats diagonal tree cuts and width, and [#13636](https://github.com/OpenRSI-Foundation/physics-commons/issues/13636) treats Lie dimension and conditioning. Theorem 4 of #5515, its fixed-input refinement and bit-reversed tree example already give incomparability at equal capped reachable sets from the same uniform input. The extension here allows overlapping masks and independent noncommuting SU(2) rotations under polynomial cell growth.
