# PC-5478 · Linear charge regulation in an idealized premelted ice film with competing defect charges

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Electrostatic boundary conditions and disjoining pressure in pure ice premelting](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5478)

**Partial result**. Partial sensitivity calculation with no crystallographic input. Facet-specific segregation energies and electrochemical calibration remain necessary.

Two capacitances and two effective chemical offsets give the electrostatic grand potential. For opposite 5 mV offsets the model deepens the 1 nm well by 0.24–2.34 percent as the capacitance ranges from 0.01 to 0.10 F per square metre. At the thermal voltage the same linear extrapolation gives 5.26–51.81 percent. The small-offset case requires compensation.

A conditional quantitative prediction for specified coefficients. No fitted segregation energies, atomistic structural correction, or measured sign is asserted. Linear continuum response at one nm is a benchmark with potentially substantial molecular corrections.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
