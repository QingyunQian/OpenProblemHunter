# PC-8032 · A uniform finite-depth comparison for QAOA on every signed predicate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Fixed-depth QAOA sparse-dense correspondence for random Max-CSPs with general predicates](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8032)

**Full solution**. Prove the sparse-to-dense fixed-angle limit for arbitrary fixed arity and predicate, including correlations within a clause.

For $`m=\alpha n`$ and $`\alpha\ge1`$ the first two disorder moments of the expected centered QAOA energy per spin differ from their Gaussian mixed-spin counterparts by $`O_{p,r,\gamma}(\alpha^{-1/2})`$ uniformly in $`n`$. Both limiting energies self-average. This allows the two limits to be exchanged for the mean.

Fixed depth and angles. The constants can grow very rapidly with depth. The dense cost has covariance $`n(\xi_f(R)-\widehat f(\varnothing)^2)`$, with the harmless independent constant removed. Moments refer to the conditional quantum expectation over the circuit output, with disorder random.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
