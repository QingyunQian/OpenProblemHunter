# PC-5478 · A charge-regulated ice-film potential from defect transfer and a quantitative opposite-sign test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Electrostatic boundary conditions and disjoining pressure in pure ice premelting](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5478)

**Partial result**. Mean-field linear-response solution with explicit matching conditions and basal-facet sensitivity calculation. Actual segregation free energies are needed to assign a unique value to the clean crystal.

After eliminating both surface charges, two capacitances and two signed chemical offsets determine the thickness-dependent electrostatic grand potential. In the worked example changing just the relative sign changes the pressure near one nm from +0.0035 to −37.65 Pa. Even the attractive case deepens the assumed well by only about 1.2 percent.

A conditional quantitative prediction for specified coefficients. No fitted segregation energies, atomistic structural correction, or measured sign is asserted. Linear continuum response at one nm is a benchmark with potentially substantial molecular corrections.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
