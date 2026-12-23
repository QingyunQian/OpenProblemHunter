# PC-11040 · A cubic lower bound on the frequency of small consecutive gaps in a fixed box

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nearest-neighbor level spacings in a fixed three-dimensional Dirichlet box](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11040)

**Partial result**. Positive density of short nearest-neighbor spacings at every scale in each eligible fixed box, without averaging the side lengths.

Let $`F_*(s)`$ be the lower limiting fraction of consecutive unfolded gaps at most $`s`$. I obtain $`\liminf_{s\downarrow0}F_*(s)/s^3\ge1000/6561`$. A positive explicit bound holds at each $`s>0`$. Every subsequential spacing law has a density bounded by one and mean one.

This does not prove convergence or the conjectured exponential distribution. The exponent three is in a lower bound only.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
