# PC-4270 · A rank-one Andreev arc leaves a fifth-power local longitudinal response on each paired sheet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Modification of low-frequency FMR spin-pumping exponents by interfacial Andreev bound states in axial point-node ferromagnetic superconductors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4270)

**Full solution**. Clean specular hard wall with parabolic spin sheets, constant axial gap coefficients and spin-conserving reflection. Local exchange samples a fixed microscopic depth. The transverse axes depend on relative pair phase.

At zero temperature the arc gives a linear circular transverse signal. The paired-sheet longitudinal channel instead starts at fifth power from arc to continuum pair creation. For one normal sheet the total longitudinal response is linear. With two same-phase sheets the reduced z and x pumping currents are both linear although the longitudinal response is fifth power.

The answer specifies an interface realization since specularity alone fixes neither the spin reflection matrix nor the exchange profile. Spin-active scattering, a coherently momentum-conserving drive or an extra surface band need separate treatment. A strict Dirichlet trace of the bare field at the wall is zero.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
