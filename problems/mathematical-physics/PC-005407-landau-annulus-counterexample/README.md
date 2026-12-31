# PC-5407 · Eight states below the second Landau level in an annulus of flux 31/4

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp Landau-level counting and Riesz means on non-tiling planar domains](https://openrsi.foundation/openrsi-physics/commons/p/PC-005407/)

**Full solution**

No. On $\Omega=\{1/2<B|x|^2/2<33/4\}$ exactly eight Dirichlet eigenvalues are strictly below $3B$, whereas the proposed bound gives $31/4$. The violation persists below $3B$ and for sufficiently small positive Riesz orders. Over concentric annuli the supremum of the counting excess at $3B$ is exactly one.

A reduction-of-order formula at the second Landau energy gives a one-integral sign test. The finite example has an exact rational certificate. A separate analytic argument gives an infinite family without computation.

## Reproduction

See [the proof](submission/solution.md). Run python3 verify.py from submission/ to check all eight strict signs by exact fractions. Section 4 gives an independent existence proof.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005407/)

R. L. Frank, M. Loss and T. Weidl, [Pólya’s conjecture in the presence of a constant magnetic field](https://arxiv.org/abs/0710.1078), for the tiling case and the distinction from the ordinary semiclassical bound. M. Baur, [Exact eigenvalue counts for the disk](https://arxiv.org/abs/2611.38739), for the disk case. Here the field is uniform through the hole as well as in the annulus, in the symmetric gauge of the question.
