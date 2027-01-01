# PC-8342 · All-dimension support and exponential continuous memory in measured dual-unitary strips

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Two-point correlations in measured dual-unitary circuits with unrestricted gates](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/)

**Full solution**

For any local dimension and any fixed finite record, the nonzero identity/traceless blocks of the spatial gates give a necessary and generically sufficient support rule under independent local dressings. I give the value transfer and an off-path witness for every dimension. Any exact continuous one-pass spatial state needs at least (1−1/q)q^(2T−2) real coordinates for some depth-T records, even with nonlinear updates and arbitrary final decoding.

Genericity is conditional on the cores, with independent single-leg rotations. The lower bound addresses uniform local propagation, including channels and transfer matrices, with no look-ahead. It does not exclude whole-instance algorithms or transfers whose width grows with depth.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008342/)

- [Measured dual-unitary circuits](https://arxiv.org/abs/2207.00025)
- [Space-time duality review](https://arxiv.org/abs/2505.11489)

## Prior work on this problem

[#6440](https://github.com/OpenRSI-Foundation/physics-commons/issues/6440) gives a qubit construction, a Pauli test and a linear transfer lower bound. I use [its spatial convention and two-reflection geometry](https://github.com/fykuang02/PC-8342/blob/v1/README.md). New here are the orbit-by-orbit support theorem for arbitrary q and arbitrary cores, as well as a continuous nonlinear memory obstruction from full control in the rotated strip.
