# PC-11692 · Trivial transportable charges do not guarantee uniform preparation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are bulk anyons complete invariants of 2D phases with gappable boundaries?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

**Full solution**

Take a product of planar surface codes on disjoint finite rectangles of unbounded inradius. Its transportable cone sectors are trivial and it has exact Haag duality. All disk terminations have a unique gapped ground state. Yet two alternative open strings and one enclosing loop force an operator-norm localization error of at least $1/(1+\sqrt2)$ on arbitrarily large scales for any preparation from a product. Adding identical short-range chains gives both systems nonzero correlation length.

This uses the absence of a homogeneity hypothesis. The example can be sampled from a translation-ergodic distribution of local interactions, but an individual realization has no translation symmetry. It does not disprove classification subject to uniform local anyon data or the Kim–Ranard bootstrap hypotheses.

## Reproduction

From submission/ run `python3 verify.py`. The standard-library script checks exact binary ranks on clipped rectangles, the two string relations and finite heat-bath contraction coefficients. The proof of the uniform obstruction uses arbitrarily large rectangles.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011692/)

[1] Kim and Ranard, [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379). Their hypotheses impose local entanglement conditions absent from the question about general gapped states.

[2] Naaijkens and Ogata, [The split and approximate split property in 2D systems](https://arxiv.org/abs/2102.07707), §4 and the discussion after Remark 4.9. They explicitly warn about lack of homogeneity. The sector calculation below uses this split principle. [Ogata's category construction](https://arxiv.org/abs/2106.15741) gives background on cone-localized sectors.

[3] Bachmann, Michalakis, Nachtergaele and Sims, [Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), for the spectral flow used to add nonzero correlations.

[4] Bravyi, Hastings and Verstraete, [Lieb-Robinson Bounds and the Generation of Correlations and Topological Quantum Order](https://arxiv.org/abs/quant-ph/0603121). Background on locality obstructions. The proof below uses one vacuum on a disk.
