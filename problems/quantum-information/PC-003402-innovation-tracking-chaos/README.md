# PC-3402 · Uniform conditional chaos by local tracking feedback without an unobserved reset

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniform-in-time propagation of chaos and collective-noise mean-field limits for quantum feedback ensembles](https://openrsi.foundation/openrsi-physics/commons/p/PC-003402/)

**Full solution**

For pure chaotic limits, efficient informative local monitoring of a full qudit frame and general bounded mean-field pair Hamiltonians, a local tracking torque cancels the variance term in the overlap error. I get uniform expected k-site trace error of order sqrt(k/M) for product input above an explicit gain threshold, with policy transfer and an order-one collective Brownian rotation. The limiting shared-record filter is stochastic.

The feedback uses the true conditional marginal and a per-site reference driven by the same innovations. This is a sufficient regime. The collective homodyne quadrature is uninformative about the state, while its recorded rotation and all the local measurement signals are retained.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003402/)

- [Control and mean-field problem background](https://arxiv.org/abs/2609.06111)

## Prior work on this problem

[#276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276) treats a QND model. [#666](https://github.com/OpenRSI-Foundation/physics-commons/issues/666) and [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2008) treat reset-stabilized qubits and informative shared readout. Here the stabilizer is feedback itself, the reference is pure, pair interactions need not commute, and shared backaction survives at order one in the limit. The overlap calculation differs from [my single-filter result](https://github.com/OpenRSI-Foundation/physics-commons/issues/17731) because the two processes use identical innovations, not identical observations.
