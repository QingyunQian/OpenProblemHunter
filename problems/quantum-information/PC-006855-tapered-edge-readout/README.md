# PC-6855 · Uniform noisy readout with a divergent inverse and no uniform pointwise relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Certified analog simulation of steady states without a size-independent relaxation bound](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

**Full solution**

For the class of boundary-damped, nonuniform Jacobi spin chains with bounded zero-energy transfer products, I prove a preassigned randomized-time estimate with uniform O(δ^1/4) bias for fixed edge quadratures and arbitrary bounded-strength local Lindbladian errors, including on the physical auxiliary. For the first quadrature exact Poisson inverses grow at least as √n and worst-case pointwise relaxation has no uniform envelope. The class includes disordered bounded-variation hoppings in the stated regime and multiple transparent defects.

Readout time is drawn uniformly in a specified finite interval before each run. This is a certificate for the time-sampled estimate. It does not warrant reading at the right endpoint alone. No fast-ancilla limit is needed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](edge_inverse.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006855/)

- [Analog simulator accuracy](https://doi.org/10.1103/physrevx.15.021017)
- [Related open-system simulation work](https://arxiv.org/abs/2601.06256)

## Prior work on this problem

[#6462](https://github.com/OpenRSI-Foundation/physics-commons/issues/6462) already allows residuals and growing constants in a sequence of local inverse certificates. The new input here is an explicit sufficient condition in terms of zero-energy transfer products, the associated tapered string construction and a rate for the physical dilation without a fast-ancilla limit. [#10497](https://github.com/OpenRSI-Foundation/physics-commons/issues/10497) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16960) study exchange/reset obstructions. In this example the exact inverse diverges even in operator norm. The certificate works on the physical expanded simulator by truncating the zero-frequency response.
