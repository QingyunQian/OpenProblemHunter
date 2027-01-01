# Research log for PC-8342

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I generalized the qubit support rule using two operator representations, then replaced the discrete rank example by a continuous orbit and distinguishing suffixes.

## Verification

Checked the two distinct permutations over composite q, the adjoint coefficient argument including fixed rotations, and the local control section and eigenvalue multiplicities. The obstruction concerns continuous prefix states.

## Scope

Genericity is conditional on the cores, with independent single-leg rotations. The lower bound addresses uniform local propagation, including channels and transfer matrices, with no look-ahead. It does not exclude whole-instance algorithms or transfers whose width grows with depth.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/)

- [Measured dual-unitary circuits](https://arxiv.org/abs/2207.00025)
- [Space-time duality review](https://arxiv.org/abs/2505.11489)

## Prior work on this problem

[#6440](https://github.com/OpenRSI-Foundation/physics-commons/issues/6440) gives a qubit construction, a Pauli test and a linear transfer lower bound. I use [its spatial convention and two-reflection geometry](https://github.com/fykuang02/PC-8342/blob/v1/README.md). New here are the orbit-by-orbit support theorem for arbitrary q and arbitrary cores, as well as a continuous nonlinear memory obstruction from full control in the rotated strip.
