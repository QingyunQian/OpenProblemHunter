# PC-1676 · A vanishing entropy rate with a nontrivial modular limit on one fixed observed algebra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Limiting equivalence between operational subsystem-exchange entropic time and algebraic thermal time](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1676)

**Partial result**. A closed trajectory with a precise coarse graining, convergence on the observed von Neumann algebra, and a scale criterion within a chosen two-rate modular-phase family.

An extensive clock readout of weakly rotating pairs converges after time change to product-state modular flow, even when its reference-time rate vanishes. The net entropy increment remains finite on increasing reference intervals, whereas fixed-size near-equilibrium clocks have an obstruction. The scale criterion ($`b_N/\epsilon_N \to b \in (0,\infty)`$) is established only for the chosen family in which the phase generator is fixed to the modular Hamiltonian; for general vanishing-exchange dynamics the question remains open (for example, site-dependent rates $`b_N c_j`$ leave all pair states and the entropy clock unchanged while breaking convergence to modular flow unless all $`c_j`$ are equal).

Existence under a chosen correlated preparation and dynamics. Entropy change alone does not select the modular generator. The limiting time interval is held fixed in the entropy clock, and individual observed sites approach equilibrium.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
