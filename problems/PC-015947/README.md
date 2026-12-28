# PC-15947 · Finite optical-port gain and a one-pole fit in a driven annular box

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15947) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** With the port at R + 7 and fixed outer field at R + 11, the selected optical gain reaches 5.29. The one-pole transfer fit has median held-out relative error 0.468 and phase error 0.323 rad. These values depend on the boundaries and coupler.

This is a finite port-and-box response only. Open vortex scattering amplitudes, outgoing resonances and validation of individual cascade elements remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10420#issuecomment-8120997108) reports that moving the wall to R + 41 at fixed spacing raises the maximum to 7.52, shortens the example band to 0.11–0.65 and changes median errors to about 0.56 and 0.52 rad. Moving the port to R + 9 instead lowers the 5.29 peak to about 2.7. Mesh checks below hold both locations fixed.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Fluid of light lecture notes](https://arxiv.org/abs/2512.14194), [rotating fluid superradiance](https://doi.org/10.1103/PhysRevD.109.105024), [waterfall resonances](https://doi.org/10.5802/crphys.278).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10420#issuecomment-8120997108) · [Revised argument](proof.md)
