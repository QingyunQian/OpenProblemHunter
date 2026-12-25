# PC-3051 · Thermal periodic nuclear electronic orbital relaxation with an independent-cell double-well test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-temperature formulation of periodic Nuclear-Electronic Orbital Density Functional Theory for anharmonic crystal structure optimization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3051)

**Partial result**. Formal finite-temperature variational framework, force and stress expressions, and a finite-dimensional test of correlation stress in an array of independent cells sharing one strain.

Use the joint Mermin constrained search, subtract both noninteracting free energies once, and differentiate at stationarity in a fixed cell chart. In an array of independent cells sharing a common strain, with electron–proton interaction inside each cell and no intercell hopping, electrostatics or exchange, the product approximation predicts strain 0.08116 at temperature 0.5 versus 0.07817 from the joint anharmonic spectrum.

The doublet calculation tests a projected model only. What remains open is a usable thermal exchange-correlation approximation for periodic NEO-DFT, an actual finite-temperature periodic NEO-DFT calculation and comparison against an anharmonic quantum-nuclear benchmark for a hydrogen-rich solid.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
