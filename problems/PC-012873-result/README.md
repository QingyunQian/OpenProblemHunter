# PC-12873 · A sharp two-design gate threshold and logarithmically many optimized connected blocks on the path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the path graph need the most connected blocks to form a unitary design?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12873)

**Partial result**. Path scaling in Conjecture 4 at order two, plus the lower bound for all fixed higher orders.

For fixed local dimension $`q`$ and fixed relative error, the first two-design time in gates is $`(n-1)(\gamma^{-1}\log n+O(1))`$ where $`\gamma=1-2q/(q^2+1)`$. At this time the mean maximum number of connected blocks over equivalent schedules is $`\Theta(\log n)`$. The lower bound applies at all orders $`t\ge2`$.

The comparison across graphs and the matching higher-order upper bound remain open. All constants can depend on fixed local dimension and accuracy. The scheduling lower bound uses only commutation of disjoint gates.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
