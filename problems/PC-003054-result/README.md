# PC-3054 · A sharp stretching bound on temperature-jump attempt times with heterogeneous barriers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical origin of anomalously short extrapolated attempt times in generalized RFOT and VFT glass fits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3054)

**Partial result**. The fixed-initial-structure diagnostic. I separate the bias from heterogeneous activated channels from a true change in attempt frequency. The equilibrium RFOT intercept by itself cannot be used in this inequality.

For a frozen Arrhenius mixture, the tangent intercept time at the $`1/e`$ relaxation point is at least the local stretching exponent times the shortest microscopic time. The bound is sharp. An exact relative entropy identity and a complementary upper bound constrain a rate-weighted activation entropy from a temperature jump and the relaxation shape.

No molecular jump data are assumed. These are identification bounds for a frozen parallel-channel model. A change of structure during the jump, interacting pathways or intrinsic temperature dependence can invalidate the diagnostic.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
