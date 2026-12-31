# PC-11354 · Nonidentifiability and conditional recovery of a four-point length in a geometric pore model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic correlation length from nanopore confinement near the glass transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

**Partial result**

In a reversible ball-event model the local one-probe relaxation functions at all radii can agree while the bulk four-point lengths differ. Within the model the length is recoverable from an ideal full diameter series if the participation law is known or if a separate two-probe observable is available. A pore can only slow down or preserve relaxation in this model.

The checks in §5 are proposed diagnostics. I do not establish an attribution rule for real liquids, a wall correction or a thermodynamic-state correction. The model cannot explain faster-than-bulk measurements such as those on salol in lubricated pores.

## Reproduction

See [the solution](submission/solution.md) for the exact transforms. In submission/ run Python 3 on verify.py to reproduce the two-species counterexample, recover the latent weights from two pore sizes and check separate pore sizes. The code uses rational arithmetic and bounded integration error.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

C. Alba-Simionesco, [Organic Glass-Forming Liquids and the Concept of Fragility](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.148.pdf), for the dependence on thermodynamic path and the indirect character of dynamical lengths. [Dynamics of small-molecule glass formers confined in nanopores](https://pubmed.ncbi.nlm.nih.gov/21428631/) illustrates changes in the relaxation spectrum and its dependence on the probe. The identifiability construction and the paired pore transforms below are proposed here.

[3] M. Arndt et al., [Length Scale of Cooperativity in the Dynamic Glass Transition](https://doi.org/10.1103/PhysRevLett.79.2077), Phys. Rev. Lett. 79, 2077 (1997), for the faster relaxation in lubricated nanopores.
