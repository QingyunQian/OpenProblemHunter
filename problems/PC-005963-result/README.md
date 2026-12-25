# PC-5963 · Certified hybrid squeezing advantage for a four-electron interferometer with erased records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal phase sensitivity and loss tolerance of hybrid one-axis-twisting and QND free-electron spin squeezing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5963)

**Full solution**. Four incident electrons, a specified finite control library, a compensated exit rotation, finite-resolution photon readout, erasure, and electron loss and counting errors. I give local information and shot-noise transmission thresholds.

At 90 percent electron transmission and photon efficiency with one percent bit errors, the refined library gives joint Fisher information 6.632287 versus 6.580246 for twisting and 4.470210 for QND. The hybrid information gain over twisting is only about 0.79 percent. Strict advantage holds for photon efficiencies from 0.87 to 1 at this transmission and noise, and fails at 0.86. The hybrid and twist-only shot-noise thresholds are identical, bracketed by 0.73113 and 0.73114 in transmission. QND alone crosses between 0.82790 and 0.82791. These results concern the stated four-electron device.

This is an existence and device-specific optimization result. It does not optimize arbitrary continuous hardware or claim a universal transmission threshold. The photon readout is a binary pointer with heralded erasure. The sensitivity is local about a calibrated bias point and uses repeated independent four-electron groups.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
