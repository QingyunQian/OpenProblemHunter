# PC-6435 · A sharp first-order cone for round Bartnik fill-ins and a dipole obstruction at criticality

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Static vacuum fill-in at the critical Bartnik mean curvature](https://openrsi.foundation/openrsi-physics/commons/p/PC-006435/)

**Partial result**

For the unit round metric and $H_t=2+t h$, the sharp first-order scaling coefficient for smooth perturbations of the Euclidean ball is $-(\langle h\rangle+|\langle xh\rangle|)/2$. Every strictly smaller coefficient is realized with positive scalar curvature and exact data. A critical fill-in with a nonzero dipole must stay at least order $\sqrt t$ away from the Euclidean ball in boundary-fixed $C^2$ gauge. For vanishing dipole the unrestricted critical scale is $1-t\langle h\rangle/2+O(t^2)$.

The first-order cone for smooth deformations and the unrestricted critical value are distinguished. Pointwise positivity in the constructed metrics permits exact correction of the mean curvature error while the boundary metric stays fixed.

## Reproduction

See [the solution](submission/solution.md). Run python3 verify.py from submission/ for exact checks of the source moment, the harmonic correction eigenvalues and the threshold examples.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006435/)

J. Jauregui, [Fill-ins of nonnegative scalar curvature, static metrics, and quasi-local mass](https://arxiv.org/pdf/1106.4339), Proposition 5, Theorem 11, the Shi–Tam bound discussed there, and Problem 2. The argument below uses the threshold and critical staticity from that work. It constructs perturbations realizing the strict interior of the affine moment constraints.
