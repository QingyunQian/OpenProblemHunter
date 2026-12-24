# PC-1192 · An exact Dirac boost intertwiner and the longitudinal correction to thermal recoil

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rindler-frame derivation of transverse-momentum detailed balance for accelerated electrons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1192)

**Partial result**. Which boost energy is quadratic in transverse momentum, and what extra condition is needed to turn a boost-channel thermal ratio into the inertial recoil ratio?

At all transverse momenta the force-corrected Dirac boost splits unitarily into $`m_\perp^2/(2F)`$ plus a universal longitudinal operator. This gives the desired KMS exponent on matched longitudinal channels. I derive the correction for unmatched channels, show why a nonzero translation recoil does not generally preserve the matching, and prove that every fixed transverse sector has the full real wedge spectrum.

I do not identify the full inertial QED emission experiment with a wedge-local stationary detector. The KMS argument alone is insufficient. A dynamical step involving the charged in/out states, spin sum, photon modes and longitudinal weights remains open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
