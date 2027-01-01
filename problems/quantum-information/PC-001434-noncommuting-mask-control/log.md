# Research log for PC-1434

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I sought a converse to the mask partition obstruction. Balanced commutators implement intersections and the polynomial cell bound controls the number of required rotations.

## Verification

Checked complemented masks, SU(2) commutator order, unit-norm rounding and phase optimization. The fixed-input lower bound is summed only over disjoint address pairs.

## Scope

The structural hypotheses specify the control model. The result concerns description length with explicitly addressed pulses and a rounding margin. It makes no efficient classical search claim and imposes no commutativity within a spin block.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

- [Open-loop control question](https://arxiv.org/abs/1304.0819)
- [Control decomposition background](https://arxiv.org/abs/2104.00728)

## Prior work on this problem

[#3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) gives library separations, [#5515](https://github.com/OpenRSI-Foundation/physics-commons/issues/5515) treats diagonal tree cuts and width, and [#13636](https://github.com/OpenRSI-Foundation/physics-commons/issues/13636) treats Lie dimension and conditioning. Here overlapping masks need not form a tree. The constructive converse uses noncommuting rotations, and the comparison theorem also detects incomparability for transfers from one fixed delocalized input.

## Revision · 2027-01-01 06:01:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17745#issuecomment-8273207084)

Narrowed the theorem to its mask and growth hypotheses and attributed the fixed-input separation to #5515.

Independent SU(2) blocks controlled by address masks with polynomial cell growth. Arbitrary Hamiltonian libraries and target families remain open.
