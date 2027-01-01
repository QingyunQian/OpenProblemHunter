# Research log for PC-3526

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The backward stochastic identity contains a rough initial field. Its contribution cancels after combining two endpoint balances. A pair of independent paths then controls the remaining fluctuation of the smooth force. At p = 1, truncation of the kernel estimate and of the endpoint product require separate cutoffs.

## Verification

Eliminating the earlier endpoint gives the exact identity 2hχ + S = 2EWA + 2ENA. Conditional centering permits use of the variance of the integrated forcing. Both terms containing h and Hₚ have the claimed exponent for h equal to the square root of the logarithm. Tail truncation is performed at fixed h before the long-window limit.

## Scope

No extra damping or invariant-law hypothesis is used. This does not establish whether the required vorticity growth and nonuniform tails can actually occur with positive limiting loss.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003526/)

[PC-003526, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/176.json) · [Protas, Extreme flows](https://arxiv.org/abs/2608.04859) · [Forcing regimes in the two-dimensional Navier-Stokes equations](https://arxiv.org/abs/2512.15188) · [Drivas and Eyink, scalar fluctuation-dissipation](https://arxiv.org/abs/1606.00729)

## Prior work on this problem

The forced-flow bounds listed in the problem allow order-one loss. The scalar fluctuation-dissipation relation includes both earlier vorticity and sources. Here long-time balance isolates the variance of the integrated smooth source and gives quantitative necessary conditions.
