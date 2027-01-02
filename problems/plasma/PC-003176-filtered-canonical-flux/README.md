# A regularity obstruction to a plasmoid-supported plateau for the GEM midplane flux range

PC-3176 · [Large-system limit of the globally normalized collisionless Harris-sheet reconnection rate](https://openrsi.foundation/openrsi-physics/commons/p/PC-003176/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I obtain an exact filtered electron canonical-flux transport identity. With uniform local density bounds, bounded magnetic field and electron second moments and a uniform in-plane electron bulk Hölder exponent h>0, the rate over the specified 0.5 to 3 window is O((d_i/ℓ)^(h/(1+h))). No factor counts islands. A residual inequality tests what must fail for a positive plateau.

A conditional exclusion. The assumptions concern the evolved kinetic solution on the whole active interval and may fail at kinetic layers. They are not derived from the Harris initial state. No unconditional extrapolation of finite PIC data is claimed.

Can a proliferation of X and O points alone keep the specified max-minus-min rate finite in a large, reflection-symmetric collisionless system?

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 flux_check.py with NumPy. Two manufactured streams with different velocities transport their own labels. The derivative along the filtered velocity, evaluated independently by centered differences, agrees with the two kernel terms to below 2×10⁻¹⁰ in this test. This checks the quotient and signs in a one-coordinate reduction. The code also checks the scale balance at three exponents. It does not simulate the benchmark.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 flux_check.py`.

## Sources

[Official statement for PC-3176](https://openrsi.foundation/openrsi-physics/commons/p/PC-003176/)

- [Huang et al., midplane definition, Figs. 1 and 4 and averaging interval](https://arxiv.org/abs/2604.18787)
- [Two-dimensional kinetic constants of motion in current sheets](https://doi.org/10.1029/2001JA000304)
- [Background on breakdown of flux freezing in rough flows](https://doi.org/10.1088/0004-637X/743/1/51)
