# PC-5056 · Sharp dimension-only one-tick bound and the uniform conjecture for two-state machines

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[One-tick extremality and the 1/e bound for binary classical automata](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5056)

**Partial result**. All one-tick lengths and all classical dimensions for the uniform bound, equality classification, and arbitrary words for machines with at most two states.

For every $`L>d`$, the probability of $`0^{L-1}1`$ is at most $`(d/(d+1))^{d+1}<1/e`$ even for unrestricted stochastic kernels. This is the sharp envelope over lengths. Equality forces $`L=d+1`$ and the sequential clock up to relabeling. The same envelope holds for every subthreshold binary word when $`d\le2`$. This proves the comparison with the one-tick word at deterministic complexity three, and gives a block criterion at general dimension.

The dimension-only envelope does not determine the fixed-length optimum when $`L>d+1`$. The one-tick comparison and the uniform bound for general words of arbitrary dimension outside the stated regimes remain open here.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
