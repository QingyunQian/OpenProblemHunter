# PC-1209 · Three-axis optical trapping at an exact coated-sphere dipole zero

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optical trapping of a metamaterial-cloaked object using shaped beams](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1209)

**Full solution**. Constructive full-wave example for a passive lossless scattering-cancellation shell and a full-solid-angle dipole beam in vacuum.

With 100 mW at one micrometre the transverse and axial restoring stiffnesses are about $`2.431\,10^{-7}`$ and $`1.596\,10^{-7}`$ N/m. Plane-wave scattering falls by over 3700 relative to the bare core. At the centered trap the incident channel has exactly zero scattering. Displacement couples it to uncancelled channels.

The result is local linear stability in the electromagnetic force field. Full angular coverage, no absorption, and specified permittivities at one frequency are assumed. It is not a Brownian escape-time or fabrication claim.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
