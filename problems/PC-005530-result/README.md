# PC-5530 · An optically written mass stripe with a finite-strip interface mode and routing error bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pump-controlled Chern interfaces from multiwave mixing or phonon–polariton interactions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5530)

**Full solution**. A lossless photonic coupled-mode construction using cross-phase modulation by a separate pump.

The pump writes a movable boundary between local twisted-cell indices 0 and 1. The interface velocity is one lattice cell per unit time at the crossing. A finite packet follows the written lane with an explicit error controlled by bandwidth and stripe width.

The model assumes externally maintained pumps, engineered differential nonlinear shifts and negligible probe nonlinearity. The phase label uses local periodic completion. Actual finite-device propagation is checked separately. Switching is between launches.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
