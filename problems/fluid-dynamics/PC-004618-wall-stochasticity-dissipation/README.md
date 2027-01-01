# PC-4618 · An interior vorticity test for Eulerian randomness and a dissipation floor at no-slip walls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Implications between Eulerian spontaneous stochasticity and kinetic-energy dissipation anomalies in 3D turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-004618/)

**Partial result**

In a simply connected vessel, a nondegenerate resolved velocity law is equivalent to randomness on an interior vorticity test and forces order-one dissipation in a layer of thickness ν. For unchanged initial data and nonzero Euler wall trace, integrated dissipation is at least cν^(3/5), even without randomness. An exact channel shear exhibits a weak anomaly without stochastic separation.

A positive liminf gives a positive anomaly on any convergent dissipation subsequence. The proof does not assert existence of a separating stochastic layer or address turbulent regimes after Euler loses regularity. All estimates concern three spatial dimensions.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004618/)

[Official PC-004618](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/230.json) · [Timing correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3623) · [Kelliher on Kato’s conditions](https://math.ucr.edu/~kelliher/papers/KatosVorticity.pdf) · [Posed context](https://arxiv.org/abs/2512.24469) · [Two-dimensional wall simulations](https://arxiv.org/abs/2611.15239)

## Prior work on this problem

Kato’s wall criterion already implies convergence if wall dissipation vanishes. I quantify a random interior-sheet implication and use a thicker corrector and the trace inequality to obtain a separate power-law floor. The finite-window normalization follows the corrected problem after challenge #3623. I found no matching solution issue.
