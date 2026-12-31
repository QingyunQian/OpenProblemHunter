# PC-11354 · What pore-size relaxation can identify about a bulk four-point length

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic correlation length from nanopore confinement near the glass transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

**Full solution**

Even with purely geometric confinement, all local one-point relaxation curves at every diameter can agree exactly while the bulk second-moment dynamical lengths differ. I give an explicit reversible event model demonstrating this ambiguity. I also derive sufficient conditions for recovery, either from a known participation law or from an additional integrated joint-persistence measurement in each pore. The latter yields an inversion and cross-geometry checks without fitting a crossover diameter.

This answers the identifiability and attribution question. The positive inversion is conditional on an independently testable geometry and event model. No numerical length is assigned to a real material. The two numerical lengths in the example are in model units.

## Reproduction

See [the solution](submission/solution.md) for the exact transforms. In submission/ run Python 3 on verify.py to reproduce the two-species counterexample, recover the latent weights from two pore sizes and check separate pore sizes. The code uses rational arithmetic and bounded integration error.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

C. Alba-Simionesco, [Organic Glass-Forming Liquids and the Concept of Fragility](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.148.pdf), for the dependence on thermodynamic path and the indirect character of dynamical lengths. [Dynamics of small-molecule glass formers confined in nanopores](https://pubmed.ncbi.nlm.nih.gov/21428631/) illustrates changes in the relaxation spectrum and its dependence on the probe. The identifiability construction and the paired pore transforms below are proposed here.
