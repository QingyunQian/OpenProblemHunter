# PC-11692 · An inhomogeneous counterexample for transportable DHR sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are bulk anyons complete invariants of 2D phases with gappable boundaries?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

**Partial result**

Partial result for inhomogeneous systems. Disjoint finite planar toric-code patches of unbounded inradius have only the vacuum irreducible transportable cone sector, exact Haag duality and uniformly gapped unique disk terminations. Nevertheless any putative uniform preparation from a product has contractive localization error at least $1/(1+\sqrt2)$ on one of three strings or loops at arbitrarily large scales. Identical added chains give both systems nonzero correlations at arbitrarily large distances.

Every individual sample contains spatial cuts and arbitrarily large code patches. A translation-invariant distribution of such samples cannot substitute for translation invariance of a state. This example leaves the classification of homogeneous phases and the Kim–Ranard axioms open.

## Reproduction

From submission/ run `python3 verify.py`. The standard-library script checks exact binary ranks on clipped rectangles, the two string relations and finite heat-bath contraction coefficients. The proof of the uniform obstruction uses arbitrarily large rectangles.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

[1] Kim and Ranard, [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379). Their local entanglement hypotheses are outside the scope of this construction.

[2] Naaijkens and Ogata, [The split and approximate split property in 2D systems](https://arxiv.org/abs/2102.07707), §4 and the discussion after Remark 4.9. They explicitly warn about lack of homogeneity. The sector calculation below uses this split principle. [Ogata's category construction](https://arxiv.org/abs/2106.15741) gives background on cone-localized sectors.

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), for the spectral flow used to add nonzero correlations.

[4] Bravyi, Hastings and Verstraete, [Lieb-Robinson Bounds and the Generation of Correlations and Topological Quantum Order](https://arxiv.org/abs/quant-ph/0603121). Background on locality obstructions. The proof below uses one vacuum on a disk.
