# PC-3404 · A delay window for qubit stabilization even from an orthogonal observer initialization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Global recurrence and Lyapunov-Krasovskii stability conditions for delayed continuous quantum feedback](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/)

**Full solution**

I give an explicit nonzero delay range for each finite gain in a dissipative qubit with QND readout and feedback from a mismatched state estimate. A common applied Hamiltonian permits exponential synchronization from every pair of histories. A bound on stochastic increments then gives exponential mean-square convergence of the full history and an entrance-time tail for every target tube.

This is a sufficient criterion for the stated class, with a conservative measurement-to-damping restriction. The observer has the correct dynamics and actual measurement record but need not have the correct initial state.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/)

- [Feedback review](https://arxiv.org/abs/2609.06111)
- [Delay stabilization background](https://arxiv.org/abs/0709.1339)

## Prior work on this problem

[#8877](https://github.com/OpenRSI-Foundation/physics-commons/issues/8877) uses frozen-record observability and a local estimate. Here an observer can start even orthogonal to the plant. The proof uses damping of their error and preserves the stabilizing sign of the current-time part of an arbitrarily large delayed gain.
