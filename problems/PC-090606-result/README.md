# PC-90606 · The regular hypergraph pressure conjecture at small fugacity uniformly in the number of sites

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the same regular hypergraph maximize hard-core pressure at every fugacity?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90606)

**Partial result**. An interval at zero for every fixed uniformity and degree, with an explicit strict loss proportional to the number of edges outside full stars.

For all $`r\ge3,d\ge2`$ there is an explicit $`p_0(r,d)>0`$ such that the conjectured sharp bound holds for every $`\lambda/(1+\lambda)\le p_0`$. There is no size, codegree or divisibility condition. The proof separates saturated cores before estimating the cost of inserting the remaining edges.

The interval can be very small. The argument leaves general intermediate and large fugacities open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
