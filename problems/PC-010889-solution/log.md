# PC-10889 · Method and checks

Starting with the known random level-set representation, use a power cutoff to bound entrance winding. Integrate the boundary density once and use the unforced generator cancellation. Truncate at a fixed time, remove the spatial cutoff, then send time to the entrance. The adjoint bracket gives smooth phase laws off zero, so Fourier expansion is performed on the density of the phase. Independent weighted quadrature checks the complex Fourier coefficients up to order 12. The exactly closed first harmonic in the β=2, δ=1 case checks the normalization.

The [first version](https://github.com/QingyunQian/OpenProblemHunter/tree/159e2140ec59bc6a3256dfce1eb5d516a6772c79/problems/PC-010889-solution) gives the phase representation. The [strengthening](origin.md) analyzes the entrance under microscopic scaling. Straighten the noise locally, compare to stationary inverse gamma diffusions and control a return to the impurity by a stopped inverse power estimate. The small remaining neighborhood requires a separate density bound for post-exit paths. Reversibility of the limiting scaled phase gives the signed first correction. The check in `origin.py` takes the small-distance limit before increasing the matrix size. It tests the constant and correction independently, including Toeplitz Gram matrices at β = 2.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
