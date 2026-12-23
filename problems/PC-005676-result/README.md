# PC-5676 · Quantitative stationary-law selection near first-shell forcing, uniformly in viscosity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does fixed noise select a unique stationary inviscid limit in 2D?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5676)

**Partial result**. An approximate uniqueness theorem for fixed fully supported noise with square symmetry and a small higher-mode tail. It yields exact Gaussian selection in a joint limit with arbitrary relative rates.

Normalize spatial measure to one, use orthonormal real modes, and take first-shell noise coefficients of common magnitude $`b>0`$. Assume equal magnitudes in each sine/cosine pair and under square symmetries. Write $`h=\sum_{|j|>1}(|j|^2-1)b_j^2\le1`$. For each polynomial of the four first-shell velocity coefficients the stationary expectation differs from that of four independent $`N(0,b^2/2)`$ variables by at most $`C_{P,b} h^{1/4}`$, simultaneously at every viscosity. Higher modes have mean squared $`H^2`$ norm $`O(h)`$. Thus every inviscid subsequential law satisfies these same estimates.

The error bound at fixed noise need not tend to zero with viscosity. Exact selection here lets the nonzero forcing tail shrink. It does not settle convergence for one arbitrary fixed noise.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
