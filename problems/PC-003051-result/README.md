# PC-3051 · Thermal periodic nuclear electronic orbital relaxation with a coupled hydrogen double-well benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-temperature formulation of periodic Nuclear-Electronic Orbital Density Functional Theory for anharmonic crystal structure optimization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3051)

**Full solution**. Finite-temperature variational formulation, pressure relaxation and an exactly solvable periodic model of a hydrogen solid in the tunneling-doublet regime.

Use the joint Mermin constrained search, subtract both noninteracting free energies once, and differentiate at stationarity in a fixed cell chart. In a periodic interacting proton–electron lattice the product approximation predicts strain 0.08116 at temperature 0.5 versus 0.07817 from the joint anharmonic spectrum.

The numerical demonstration is a model hydrogen crystal, not an ab initio prediction for ice or sulfur hydride. The two-state nuclear subspace describes an anharmonic double well below its intrawell excitation scale. Exchange between different cells is neglected in the benchmark only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
