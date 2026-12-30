# PC-4132 · Pressure-work bounds conditional on a common boson-peak length

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004132/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14154#issuecomment-8209998543) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/884e4072dae8df6d21728d86bb3e35c85154dd89/problems/condensed-matter/PC-004132-activation-saddle)

**Partial result.** The expansion term alone gives a coefficient 0.0282 for the compact-interface example. An unconstrained log tension derivative of one per GPa would add 0.374 nm³ at the stated row-11 saddle scale.

The pressure derivatives and the common conversion factor are uncalibrated. The total activation volume is not predicted.

Hong already proposes the fast-length correspondence. I derive saddle-ratio bounds and quantify when omitted pressure terms would defeat the comparison.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with NumPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004132/)

- [Temperature Dependence of Structural Relaxation in Glass-Forming Liquids and Polymers](https://www.mdpi.com/1099-4300/24/8/1101), Fig. 12 and the pressure puzzle.
- [Liang Hong, 2010 doctoral dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline), Chapter IV, Tables 4.1 and 4.2, Eqs. (4.11)–(4.22) and Chapter VI.
- [Hong, Novikov and Sokolov, dynamic heterogeneities, boson peak and activation volume](https://pubmed.ncbi.nlm.nih.gov/21797373/), pressure and temperature trends.
- [Hong, Novikov and Sokolov, cooperativity and fragility](https://impact.ornl.gov/en/publications/is-there-a-connection-between-fragility-of-glass-forming-systems-/), original comparison.
