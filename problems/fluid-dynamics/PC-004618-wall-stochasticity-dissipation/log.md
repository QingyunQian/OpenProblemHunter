# Research log for PC-4618

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof first specifies what part of sheet randomness survives velocity resolution, then uses two thicknesses in the collar estimate for distinct purposes. The counterexample was checked on a fixed time integral to respect the timing clarification.

## Verification

For δ=ν the two collar costs in the relative energy inequality are proportional to √Dν and Dν. For δ=ν^{4/5}, dissipation o(ν^{3/5}) makes both o(ν^{2/5}), contradicting the nonzero Euler trace. The odd sine grid has spacing 2√ν and the height-averaged derivative norm has the Parseval factor 1/2. The shear force is independent of viscosity.

## Scope

A positive liminf gives a positive anomaly on any convergent dissipation subsequence. The proof does not assert existence of a separating stochastic layer or address turbulent regimes after Euler loses regularity. All estimates concern three spatial dimensions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004618/)

[Official PC-004618](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/230.json) · [Timing correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3623) · [Kelliher on Kato’s conditions](https://math.ucr.edu/~kelliher/papers/KatosVorticity.pdf) · [Posed context](https://arxiv.org/abs/2512.24469) · [Two-dimensional wall simulations](https://arxiv.org/abs/2611.15239)

## Prior work on this problem

Kato’s wall criterion already implies convergence if wall dissipation vanishes. I quantify a random interior-sheet implication and use a thicker corrector and the trace inequality to obtain a separate power-law floor. The finite-window normalization follows the corrected problem after challenge #3623. I found no matching solution issue.
