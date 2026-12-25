# PC-3751 · An emission-coupled vibronic reset channel reverses pulsed photon statistics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pump-wavelength dependence of photon coincidences from one strongly coupled dye molecule](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3751)

**Full solution**. Constructive mechanism test at both pump wavelengths, with full-pulse factorial moments, intra-pulse re-excitation and independent metal emission.

One hot-ground-state repump rate held fixed while the cold absorption changes gives molecular coincidences 1.644 and 0.275 at 520 and 590 nm. Adding 40 percent Poisson background gives 1.232 and 0.739. All four fall inside the quoted intervals. Equalizing the two absorption rates removes the bunching in this scan.

This is a forward model with illustrative rates chosen to test feasibility. It does not determine the actual hot-band absorption cross section, fit spectra or uniquely identify the mechanism from two coincidences. The predicted interpolation is conditional on the stated pump law.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
