# PC-91650 · Multipole bounds on the all-time diameter of a single Euler patch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can the diameter of one smooth planar Euler vortex patch tend to infinity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091650/)

**Partial result**

For m-fold symmetric patches with bounded absolute m-th moment the diameter is O(1+t^(1/(m+2))). For arbitrary patches, saturation of the quarter-power bound requires either loss of second-moment tightness or a persistent time-averaged quadrupole. An unconditional bound on the asymptotic growth coefficient tends to zero at the disk.

The extra moment condition for the improved exponents is not automatic. Neither boundedness of all diameters nor an example escaping above every threshold follows.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091650/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16460)

[PC-091650, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/4582.json) · [Cao, Fan and Wang, Theorem 1.1 and Lemma 2.2](https://arxiv.org/pdf/2609.16869) · [Fan, Guo and Luo](https://arxiv.org/abs/2611.23059v1)

## Prior work on this problem

Cao, Fan and Wang obtained the quarter-power bound by a moment convolution. Fan, Guo and Luo obtained arbitrarily large finite excursions with target-dependent initial data. The proof here subtracts lower complex multipoles in a modified convolution to control the growth of an individual patch.
