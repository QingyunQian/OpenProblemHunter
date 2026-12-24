# PC-5963 · Certified hybrid squeezing advantage for a four-electron interferometer with erased records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal phase sensitivity and loss tolerance of hybrid one-axis-twisting and QND free-electron spin squeezing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5963)

**Full solution**. Exact local phase-information optimization on a specified finite-control device, with electron loss, finite-resolution photon readout, erasure, and electron counting errors. I answer the phase-uncertainty branch.

At 90 percent electron transmission, 90 percent photon efficiency and 1 percent bit errors, the best joint information is 6.607004, versus 5.882732 for twisting and 4.415047 for QND alone. Both stages are active at the optimum. With larger losses the optimized hybrid can instead turn off QND. All comparisons are rational before display rounding.

This is an existence and device-specific optimization result. It does not optimize arbitrary continuous hardware or claim a universal transmission threshold. The photon readout is a binary pointer with heralded erasure. The sensitivity is local about a calibrated bias point and uses repeated independent four-electron groups.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
