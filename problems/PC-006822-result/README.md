# PC-6822 · Retarded recoil of a relativistically moving, deforming two-lobe charge distribution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Desingularized integral-equation modeling of relativistic electromagnetic radiation reaction on deformable finite-size particles](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6822)

**Full solution**. A conserved timelike example and a localized reciprocity calculation of the period-integrated self four-force, with nonzero spatial recoil, an independent far-field check and a boosted laboratory prescription.

A phased pair of trilinear charge-displacement profiles gives normalized outward power and z momentum about 1.268815 and 0.552818. The volume scheme reaches relative discrepancy below 0.0001 for both on a 32-cell-per-axis grid per lobe. The impulse transforms as a four-vector.

The observable is the cycle impulse. Instantaneous bound-field momentum is not discarded in a time-resolved calculation. The material current is prescribed, and external stresses and work are needed to sustain it. No rigid-particle equation of motion is assumed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
