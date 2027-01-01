# Research log for PC-9807

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

Changing the amplitude already changes the energy. To keep the entire scalar distribution fixed instead, the construction varies along incompressible flows. Local oscillatory stream functions give arbitrarily large negative subspaces for the energy Hessian. Conservation then rules out even weak attraction.

## Verification

The positive derivative pairing has multiplier |ξ|^(2−2s). Since s<1 the low frequencies of compactly supported rearrangement increments are integrable in the stated energy norm. Disjoint cutoffs keep the local quadratic terms diagonal while the smoothing terms vanish. Weak lower semicontinuity and invariance under every rigid motion preclude subsequential return without any uniform higher-norm bound at large time.

## Scope

An energy obstruction to convergence gives no singularity. It concerns a fixed target. The rearrangement statement uses Sobolev or smooth neighborhoods. The unrestricted open-set obstruction also applies in the usual stronger Gevrey classes.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009807/)

[PC-009807, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/490.json) · [Castro, Faraco, Mengual and Solera](https://arxiv.org/abs/2502.10274) · [Castro, Fernández and García, nonradial stationary solutions](https://arxiv.org/abs/2608.00563)

## Prior work on this problem

The source poses convergence and global regularity questions together. Nearby amplitude rescalings already obstruct attraction to an exact fixed profile. The negative-index argument goes further by keeping the full scalar distribution fixed and ruling out even aligned distributional return.
