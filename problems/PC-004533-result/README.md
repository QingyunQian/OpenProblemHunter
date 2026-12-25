# PC-4533 · Dipole extinction of a depleted InSb sphere from a two-fluid Neumann expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effect of surface carrier depletion on the acoustic plasmon peak of InSb nanospheres](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4533)

**Full solution**. Quasistatic two-fluid calculation for specified intrinsic density profiles at 300 K, including the polarizable depleted layer and an extension to graded radial inputs.

For equal, complete depletion of both species in the outer 20 nm of a 100 nm radius sphere the first peak moves from 4.75 to 5.60 in units of $`10^{12}`$ rad/s. The low-band extinction area drops from 0.483 to 0.378 in the stated units while fractional peak-to-valley contrast rises from 0.349 to 0.522. A graded electron depletion with hole accumulation instead gives a peak near 4.73, area 0.618 and contrast 0.408. The sign of the weight change depends on the two profiles.

A model calculation for complete common depletion in a shell. Actual electron and hole profiles need not coincide. This is extinction in the leading electric dipole approximation, without a fitted surface damping rate. Visibility here means spectral contrast and absolute signal, not a particular detector threshold.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
