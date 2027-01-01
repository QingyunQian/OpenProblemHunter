# PC-3526 · A logarithmic vorticity lower bound for an enstrophy anomaly without drag

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Enstrophy dissipation anomaly with fixed-shape forcing in two-dimensional Navier–Stokes flow](https://openrsi.foundation/openrsi-physics/commons/p/PC-003526/)

**Partial result**

Positive limiting enstrophy loss requires the long-time mean of the p-th absolute vorticity moment to grow at least as log(1/ν)^((p−1)/2) for each 1<p≤2. It also precludes uniform integrability of the first absolute moment in the long-time space-time averages.

No extra damping or invariant-law hypothesis is used. This does not establish whether the required vorticity growth and nonuniform tails can actually occur with positive limiting loss.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003526/)

[PC-003526, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/176.json) · [Protas, Extreme flows](https://arxiv.org/abs/2608.04859) · [Forcing regimes in the two-dimensional Navier-Stokes equations](https://arxiv.org/abs/2512.15188) · [Drivas and Eyink, scalar fluctuation-dissipation](https://arxiv.org/abs/1606.00729)

## Prior work on this problem

The forced-flow bounds listed in the problem allow order-one loss. The scalar fluctuation-dissipation relation includes both earlier vorticity and sources. Here long-time balance isolates the variance of the integrated smooth source and gives quantitative necessary conditions.
