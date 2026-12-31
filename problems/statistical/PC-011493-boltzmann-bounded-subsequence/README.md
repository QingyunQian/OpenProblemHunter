# PC-11493 · Bounded snapshots force exponential relaxation of hard-potential Boltzmann gases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unconditional weighted-sup-norm relaxation of large-data periodic Boltzmann mild solutions](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/)

**Partial result**

Every physically admissible global mild solution under the stated local bounds relaxes exponentially in the original weighted supremum norm if a sufficiently high polynomially weighted amplitude has finite liminf. Any nonrelaxing solution must therefore have amplitude tending to infinity, even in a lower sufficiently high weight.

The bounded subsequence is an additional hypothesis. This excludes repeated excursions from bounded snapshots as a counterexample mechanism, without proving the needed liminf bound from conservation and entropy alone. The final relaxation step uses Theorem 1.20 of arXiv:2610.12093v3.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/)

[PC-011493](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/) · [He, Jiang, Kim, Lee and Park, v3, §4.1 and Theorem 1.20](https://arxiv.org/abs/2610.12093v3) · [Goel, v2, hard spheres](https://doi.org/10.5281/zenodo.25771235) · [Cao, #16479, related PC-11494 manuscript §§3,5,9](https://github.com/gitchw/physics-commons-contributions/blob/ac9b7fb14aaf593c1dc48270fe75d6849d40a440/pc11494/proof.md)

## Prior work on this problem

No earlier submission on PC-11493 was found. On the related PC-11494, [Cao #16479](https://github.com/OpenRSI-Foundation/physics-commons/issues/16479) proves a local-moment reduction and finite initial tests. This result uses the velocity estimates and dispersion argument there. It requires only a subsequence of bounded polynomial snapshots and derives the uniform control needed for exponential decay.
