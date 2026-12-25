# PC-12872 · Strict high-precision optimality of the complete graph for two-copy designs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the complete graph minimize the gate count of graph-sampled unitary designs?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12872)

**Partial result**. The first relative-CP hitting time as the tolerance decreases at fixed graph size, local dimension and moment order.

For two copies the complete graph eventually beats every other connected simple graph strictly. At every order it minimizes the leading coefficient of $`\log(1/\epsilon)`$, strictly against every irregular non-star. A second-moment defect gives an explicit sufficient precision threshold in all the strict cases.

The argument leaves the ordering at intermediate error open. For higher copies it does not show strictness for stars or regular graphs.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
