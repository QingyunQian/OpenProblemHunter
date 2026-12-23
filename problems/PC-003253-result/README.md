# PC-3253 · A rare-fold threshold for the quarter-power law with actual adjacent saddles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic B^(1/4) power-law distribution of small potential-energy barriers in melt-quenched structural glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3253)

**Partial result**. A criterion on the thermodynamic joint intensity and a family of finite-dimensional interacting soft-coordinate models with equilibrium initial sampling and deterministic quenching.

In this class the double-well frequency law is asymptotically proportional to $`\omega^4`$ and $`B/\omega^4`$ converges in probability at low frequency to $`1/16`$. Nevertheless, a population of relative order $`\omega^r`$ produces the barrier exponent $`\min(1/4,(r-1)/6)`$ for any $`r>0`$. This uses actual index-one saddles counted once, with bounded polynomial coefficients in the local wells.

The model is a disordered lattice of continuous soft coordinates. It is not a translation-invariant structural particle melt. Determining the relative fold intensity in the latter and validating the assignment to modes remain open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
