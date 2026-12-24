# PC-10282 · Syndrome extraction on cycles has a gap approaching two, with a logarithmic universal ceiling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bell-pair budgets for exact stabilizer syndrome extraction on cyclic processor networks](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10282)

**Partial result**. Exact feasibility and optimal total budgets for a family of stabilizers on every connected graph with data at every vertex. General upper bound for arbitrary placements.

For two independent global parity checks on the $`n`$-cycle, the cut minimum is $`n`$ and the operational minimum is $`2(n-1)`$. More generally the worst allocation property for the all-terminal parity family is characterized exactly. Every stabilizer instance has operational cost at most $`O(\log |V|)`$ times its cut minimum.

This settles insufficiency, an unbounded additive gap, and the exact worst ratio within the all-terminal parity family for fixed vertex count. It leaves the general classification and sharp universal ratio open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
