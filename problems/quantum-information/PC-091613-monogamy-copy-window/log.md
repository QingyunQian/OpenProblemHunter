# Research log for PC-91613

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The argument replaces the grouped product condition number with a random subset expansion. A single encoded qubit can reveal only bounded total squared correlations to disjoint fragments. Random coloring converts that restriction into the stated absolute spectral bound.

## Verification

Checked the trace-norm estimate in the Pauli expansion, including the factor 1/2 in negativity. Conditional measurements preserve the unconditioned marginal of each future fragment, permitting Jensen before telescoping. The coloring probability h p_i is at most one. Alice's Schmidt support is compressed once across the entire cut, and the empty subset gives exactly the positive term in (4). The copy window still depends on the spectral excess.

## Scope

The sufficient window diverges as ε tends to zero. It does not establish an ε valid simultaneously for all k. It improves direct spectral comparison by a logarithmic factor in copy count for unrestricted spectra. The all-copy results with extra dimension or spectral-shape constraints address a different parameter regime.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091613/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866)

[1] [Proposal #15866](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866), Johnston and Lovitz, [Entangled states that remain undistillable under every global unitary](https://arxiv.org/abs/2612.34897), and [problem review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455).

[2] Soga, [filtered-resource bounds #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151). Cao, [Schatten-four criterion #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) and [fixed materials](https://github.com/gitchw/physics-commons-contributions/tree/4b5a23b8c6d1cab95890073533daee820cf6baab/pc91613).

[3] Qi and Ranard, [Emergent classicality in general multipartite states and channels, v3](https://arxiv.org/abs/2001.01507v3), and [Brandão, Piani and Horodecki](https://arxiv.org/abs/1310.8640), for the preceding ideas of emergent classicality of disjoint fragments and adaptive information extraction. The specific qubit bound used here is proved below.

## Prior work on this problem

[Review #16455](https://github.com/OpenRSI-Foundation/physics-commons/issues/16455) stresses grouped Schmidt rank. [Soga #16151](https://github.com/OpenRSI-Foundation/physics-commons/issues/16151) studies filtered resources and [Cao #16547](https://github.com/OpenRSI-Foundation/physics-commons/issues/16547) proves a Schatten-four criterion for all copies. This proof gives a longer finite-copy guarantee with no multiplicity or dimension restriction. It does not replace those all-copy results.
