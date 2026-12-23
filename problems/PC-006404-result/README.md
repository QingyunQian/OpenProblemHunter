# PC-6404 · Overlap predictions from zero-field replicas with a finite-size correction and a fixed-field continuation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Analytical prediction of overlap distributions in 3D spin glasses beyond the weak vanishing-field reweighting regime](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6404)

**Full solution**. A controlled response construction for both laws, from finite boxes to fixed-field equilibrium. It specifies additional inputs and absolute errors. It does not assume the existence of a unique limiting overlap law.

For bounded tests the zero-field overlap array gives a Gaussian prediction with error $`O((\beta h)^4/N)`$, even for growing $`h`$. An explicit first correction uses up to four-spin multi-overlaps and leaves error $`O(((\beta h)^6+(\beta h)^8)/N^2)`$. A second representation by zero-field magnetization-resolved responses covers fixed fields with a total variation guarantee.

This answers the request for a controlled prediction given response data. At fixed field the data can involve exponentially rare zero-field sectors. No polynomial-time sampling or numerical solution of the finite-field spin glass is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
