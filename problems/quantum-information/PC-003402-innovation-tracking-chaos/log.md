# Research log for PC-3402

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I chose a pure reference with its own innovation drive, and used the commutator feedback to offset the exact variance penalty. The fluctuation bound retains the joint finite state.

## Verification

Verified the independent-innovation cross term, torque sign and missing self term. Checked off-diagonal fluctuation products by commuting the two different-site projections. Conditional and path-supremum claims are separated.

## Scope

The feedback uses the true conditional marginal and a per-site reference driven by the same innovations. This is a sufficient regime. The collective homodyne quadrature is uninformative about the state, while its recorded rotation and all the local measurement signals are retained.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003402/)

- [Control and mean-field problem background](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276) treats a QND model. [#666](https://github.com/OpenRSI-Foundation/physics-commons/issues/666) and [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2008) treat reset-stabilized qubits and informative shared readout. Here the stabilizer is feedback itself, the reference is pure, pair interactions need not commute, and shared backaction survives at order one in the limit. The overlap calculation differs from [my single-filter result](https://github.com/OpenRSI-Foundation/physics-commons/issues/17731) because the two processes use identical innovations, not identical observations.
