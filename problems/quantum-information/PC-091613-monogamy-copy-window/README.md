# PC-91613 · A logarithmically longer dimension-independent window for absolute undistillability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a dimension-independent bound on the eigenvalue ratio rule out entanglement distillation after any global unitary?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/)

**Partial result**

A ratio at most 1 + ε guarantees absolute k-undistillability whenever (1 + ε)^k ≤ (2/3)√⌊(1 + ε)/ε⌋. Thus any distillation at small ε needs more than [log(1/ε) − log(9/4)]/(2 log(1 + ε)) copies. The proof allows different states, local dimensions and global unitaries at the different sites. The key estimate bounds the sum of squared negativities of an encoded qubit with arbitrary disjoint blocks.

The sufficient window diverges as ε tends to zero. It does not establish an ε valid simultaneously for all k. It improves direct spectral comparison by a logarithmic factor in copy count for unrestricted spectra. The all-copy results with extra dimension or spectral-shape constraints address a different parameter regime.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866)

[1] [Proposal #15866](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866), Johnston and Lovitz, [Entangled states that remain undistillable under every global unitary](https://arxiv.org/abs/2612.34897), and [problem review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455).

[2] Soga, [filtered-resource bounds #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151). Cao, [Schatten-four criterion #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) and [fixed materials](https://github.com/gitchw/physics-commons-contributions/tree/4b5a23b8c6d1cab95890073533daee820cf6baab/pc91613).

[3] Qi and Ranard, [Emergent classicality in general multipartite states and channels, v3](https://arxiv.org/abs/2001.01507v3), and [Brandão, Piani and Horodecki](https://arxiv.org/abs/1310.8640), for the preceding ideas of emergent classicality of disjoint fragments and adaptive information extraction. The specific qubit bound used here is proved below.

## Prior work on this problem

[Review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455) stresses grouped Schmidt rank. [Soga #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151) studies filtered resources and [Cao #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) proves a Schatten-four criterion for all copies. This proof gives a longer finite-copy guarantee with no multiplicity or dimension restriction. It does not replace those all-copy results.
