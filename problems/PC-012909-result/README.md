# PC-12909 · The first smoothed nodal-length correction on disks and circular sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Order of the boundary correction to mean nodal length in separable planar billiards](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12909)

**Full solution**. A family beyond rectangles. Unit disk and arbitrary fixed Dirichlet circular sectors of unit radius, in the separated real basis and smooth square-root windows. No universality statement for arbitrary separable metrics.

For the disk the normalized mean is $`F+(F-1-8/(3\pi))/k+o(1/k)`$ with $`F`$ the explicit bulk integral below. A sector of angle $`\beta`$ adds $`2(F-1-1/\pi)/(\beta k)`$ to this expression. Both coefficients are strictly negative. The proof controls the grazing modes separately.

This resolves the order for polar examples including a continuously variable angle. It does not give an ellipse formula. Restoring radius multiplies k by that radius in dimensionless expressions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
