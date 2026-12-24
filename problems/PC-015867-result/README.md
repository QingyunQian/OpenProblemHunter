# PC-15867 · Sharp mixed-state visibility disk from the two rotated Gaussian marginals

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Complementarity of one- and two-particle visibilities for mixed and purified bipartite Gaussian states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15867)

**Full solution**. Extension (i) in the four-packet slit space, allowing arbitrary mixtures and phases. I give the exact high-precision region and uniform finite-precision control with a specified fringe extraction.

For each one-particle visibility $`V_i`$, $`V_i^2+D^2\le1`$ in the sharp-packet limit, and every point of this quarter disk is realized even with $`V_1=V_2`$. The difference of the two rotated contrasts equals the smaller singular value of the equatorial correlation matrix. The deficit separates into a spectral weight and an axis mismatch.

This answers the mixed-state alternative. It does not address a third system. The exact disk is a limiting statement for fixed nonzero slit offsets, with a separate error estimate at finite precision.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
