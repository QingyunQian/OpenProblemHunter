# PC-3735 · Exact real-density caloron prime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003735/) · **Full solution**

For massless fundamental quarks at positive temperature in the charge-one Harrington–Shepard background, the one-loop relative weight is exactly \(\exp(-N_f\rho^2\mu^2)\). The proof uses an infinite-volume regulated continuation, with an explicit exponentially small bound on the heavy correction. It does not assign a fugacity sum to the unregulated winding series at real chemical potential.

Run `python3 verify.py` (standard library). The program checks the regulator identity, compares the unitary-twist image sum with the closed expression at twelve points, and checks the spin normalization by a Cauchy integral. The continuation and convergence estimates are analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
