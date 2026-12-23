# PC-3123 · Both spherical spectral partition limits exist with power rates and reduce to one finite-square inequality

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hexagonal energy limits for spectral partitions of the round sphere](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3123)

**Partial result**. Existence with an error estimate for both sequences. The two constants are characterized by planar infima, and a single necessary and sufficient planar inequality for the joint hexagon claim follows. The inequality itself is open.

For each objective the normalized spherical value differs by $`O(k^{-1/8})`$ from its own planar constant. The unit square has error $`O(k^{-1/5})`$. Both spherical limits are the unit hexagon eigenvalue if and only if every finite disjoint family in the open unit square has sum of first eigenvalues at least that eigenvalue times the square of the family size.

This proves convergence, including for the maximum, but does not identify either limiting value with the hexagon or prove that the two constants coincide.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
