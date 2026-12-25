# PC-4956 · A subtracted spectator sum and an explicit mixed-mode correction in power-law inflation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Subtraction of the squared Mukhanov–Sasaki Hamiltonian and its intermode terms](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4956)

**Full solution**. Leading mixed contribution of the squared free Hamiltonian in the gauge-fixed interaction picture, with a fixed infrared box, a specified subtraction scheme and a finite observation interval.

In a normal Hamilton–Jacobi clock agreeing with conformal time on the chosen background, the coefficient of the square is $`-\kappa/[2L^3(a')^2(1-\epsilon/3)]`$. The subtracted spectator term vanishes in the index-three-halves vacuum. For $`a=A(-\eta)^{-2}`$ the mixed fractional correction is $`27\kappa B_q/(20L^3A^2)`$ times $`(24/5)\log(1/(-q\eta_f))+O(1)`$ at fixed initial time. Here $`B_q=3(L/2\pi)^5\sum_{n\ne0}|n|^{-5}-q^{-5}`$. I give a finite-time upper bound for omission. This is a statement about the specified subtracted vertex in a product state, not the complete order-$`\kappa`$ spectrum.

This computes only the indicated interaction. The finite subtraction is a renormalization condition, not a unique covariant completion of quantum gravity. It can shift quadratic background terms. A prediction combining other gravitational vertices, state preparation and counterterms requires matching in the same scheme.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
