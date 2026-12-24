# PC-5716 · Liquid-core chiral sum-frequency generation with discrete pump phase resets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quasi-phase-matching of multicolor synthetic chiral light for nonlinear chiral spectroscopy in liquids](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5716)

**Full solution**. Design for a homogeneous model chiral liquid with specified dispersion, a circular conducting guide and mode-selective coherent pump injection.

Two TM pumps have a strictly signed radial overlap with a TE sum-frequency port. Twenty phase-reset sections give over 11 times the source amplitude per coherence length, whereas a guide with no resets cancels exactly in the lossless limit.

An idealized design, with no claim of measured liquid parameters. It requires weak conversion, small specified propagation losses and frequency-selective side feeds. The tolerance is on actual in-guide modal amplitudes. No domain reversal of the liquid is required.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
