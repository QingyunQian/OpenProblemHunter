# PC-3781 · Exponential spacing accuracy through all but O(L log L) levels of the square-lattice cross tower

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic equal spacing of the nearest-neighbor cluster scar tower in quasilocal square lattices](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3781)

**Partial result**. A uniform bound for the entire range with at least $`C_\mu L\log L`$ uncovered sites, including densities approaching close packing.

I bound the deviation from the prescribed affine spectrum by $`C J\exp(-c_\mu L)`$ simultaneously up to this threshold. The proof uses a uniform $`2^{24}`$ bound on covering multiplicities and a local repacking argument costing the exponential of a perimeter times a logarithm. The number of uncontrolled levels is subextensive.

The remaining window may contain the maximum requested in the problem. Neither convergence of that maximum nor a counterexample is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
