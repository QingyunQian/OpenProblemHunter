# PC-2318 · A thermal curvature bound for each limiting crystal-cell profile, even after registry selection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Body-centered-cubic order in classical three-dimensional jellium at positive temperature](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2318)

**Partial result**. Necessary restrictions on positive-temperature BCC order. These apply without assuming a crystalline ground state, a pure-phase decomposition or a bulk pinning field.

For a unit Coulomb coefficient and any fixed candidate BCC lattice, each subsequential empirical profile modulo its cell has almost surely a bounded density $`f`$ with Fisher information at most $`C=4\pi\beta\rho`$. Every heat regularization satisfies $`\Delta\log f_t\ge-C`$. A pointwise peak cap and simultaneous Bragg bounds follow. The result allows a configuration-dependent common translation. The same curvature constraint applies directly to any periodic local one-point limit with exterior phase selection.

This sets a lower scale of thermal spreading, not a positive lower bound on order. It does not show that a nonuniform profile occurs, or select BCC among competing lattices.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
