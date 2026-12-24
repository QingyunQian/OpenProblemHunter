# PC-6941 · A single cheap GHZ stabilizer defect gives strict separation from the fidelity ceiling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Genuine multipartite dimensionality witnesses with local pairwise mode mixing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6941)

**Full solution**. The explicit upper-bound alternative for every $`N\ge3`$, every $`d=2^n`$ and all $`2\le k<d/2`$. Two tensor-product Pauli bases suffice if correlations can be postprocessed jointly.

The witness has unique maximum one at the target, fidelity ceiling $`F_k=k/d`$, and dimensional ceiling $`M_k\le3k/d-1<F_k`$ in the requested range. The separation is achieved on actual states of fidelity exactly $`k/d`$.

The upper bound is not asserted to equal the dimensional optimum. I give a local phase rotation of the target attaining the fidelity ceiling at full local rank.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
