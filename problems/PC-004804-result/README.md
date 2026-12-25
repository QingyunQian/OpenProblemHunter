# PC-4804 · Same-query removal of quantum PCP adaptivity and the sharp rejection factor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Eliminating adaptivity from perfectly complete quantum PCPs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4804)

**Full solution**. The measured-index quantum PCP model with one proof. I give a same-query affirmative answer and determine the sharp worst-case rejection factor up to arbitrarily small additive error for simulations preserving every zero-rejection witness.

There is a direct compiler with exactly $`R'=4^{1-q}R`$ for the rejection operator, using at most $`q`$ proof qubits. A second compiler achieves $`R'\succeq 2^{1-q}(R-\epsilon I)`$ with exact kernel inclusion. A pointer family proves that the limiting factor $`2^{1-q}`$ is optimal in this pointwise model.

All access indices are classical measurement outcomes. The lower bound is for preservation on the original proof space and the original query budget. It is not a lower bound on a promise problem under changes of encoding. The exact gate library includes Bell preparation and measurement, inverses, and reversible classical computation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
