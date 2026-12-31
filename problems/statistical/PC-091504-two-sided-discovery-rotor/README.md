# PC-91504 · Two-sided discovery times give an inradius above 1.95 for the square-lattice rotor shape

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a clockwise rotor walk on the square lattice grow a disk?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/)

**Partial result**

In the $4n$-return normalization I obtain centered inradius strictly greater than $39/20$ and support greater than $200/97$ at any regular boundary point with a coordinate normal. The compatible-input entropy budget drops to $0.882$ bits per site, improving the $0.947$ used for the $1.88$ bound in #16339.

The common-circuit flux transfer and cycle frequency estimates are attributed to earlier work. The changes are the two-ended ordering constraints for discovery times and a negative-dependence estimate for marked matchings. The axial estimate assumes a regular point with that normal.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682)

[Proposal #14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682), [Bou-Rabee and Peres](https://arxiv.org/abs/2608.23545), Lemma 2.1 and passage convergence, [Kuang #16090](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504/README.md) for the cut and flux arguments, [Cao #16339](https://github.com/gitchw/physics-commons-contributions/blob/2776a29e7b0db70119514fdf7a1d5556deac409e/pc91504/proof.md) for the marked-cycle injection, frequency bounds in §4 and entropy-to-support argument in §§6–7.

## Prior work on this problem

[Kuang #16090](https://github.com/OpenRSI-Foundation/physics-commons/issues/16090) gave the flux and cut method. [Cao #16339](https://github.com/OpenRSI-Foundation/physics-commons/issues/16339) used last exits to obtain 1.88. Two refinements of the entropy estimate now yield a strict lower bound of 1.95.
