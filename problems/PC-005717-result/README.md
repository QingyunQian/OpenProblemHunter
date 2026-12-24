# PC-5717 · A unit-winding guided chiral interferometer with a certified angular phase margin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Guided photonic architectures for chiral topological light and imperfection-resilient enantio-sensitive observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5717)

**Full solution**. Explicit two-frequency modal design and enantiomer-odd intensity readout, including a perturbation budget for the drive, detected modes and leakage.

A TM fundamental and helical TE reference give charge one on a finite cylinder. With a fourth-order isotropic dipole response and a selected TE signal port, the first angular intensity coefficient changes sign. Under the stated joint errors the phase separation differs from pi by less than 0.2 radians.

This uses an ideal mode sorter, matched linear refractive index and specified weak nonlinear law. It predicts a calibrated fringe contrast. Port extinction and small relative leakage into the weak signal must be met experimentally. No claim about shot noise of a particular apparatus.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
