# PC-6855 · Uniform noisy readout with a divergent inverse and no uniform pointwise relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Certified analog simulation of steady states without a size-independent relaxation bound](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

**Full solution**

For a boundary-damped XX chain I give a uniform O(δ^1/4) bias at a randomized preassigned deadline under arbitrary local Lindbladian errors on the physical system and its damped ancilla. The observable has no size-independent worst-case relaxation envelope, and every exact adjoint Poisson solution has norm at least sqrt(n)/2. A tapered approximate solution suffices.

Readout time is drawn uniformly in a specified finite interval before each run. This is a certificate for the time-sampled estimate. It does not warrant reading at the right endpoint alone. No fast-ancilla limit is needed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](edge_inverse.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

- [Analog simulator accuracy](https://doi.org/10.1103/physrevx.15.021017)
- [Related open-system simulation work](https://arxiv.org/abs/2601.06256)

## Prior work on this problem

[#6462](https://github.com/OpenRSI-Foundation/physics-commons/issues/6462) assumes a bounded local inverse. [#10497](https://github.com/OpenRSI-Foundation/physics-commons/issues/10497) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16960) study exchange/reset obstructions. In this example the exact inverse diverges even in operator norm. The certificate works on the physical expanded simulator by truncating the zero-frequency response.
