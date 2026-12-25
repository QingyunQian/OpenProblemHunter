# PC-3751 · Conditional photon bunching from a vibronic reset channel at two pump wavelengths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pump-wavelength dependence of photon coincidences from one strongly coupled dye molecule](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3751)

**Partial result**. One sufficient mechanism for chosen pump rates, using full-pulse factorial moments. Inferring the wavelength dependence of hot and cold absorption from a measured spectrum or a Franck–Condon model remains open.

I interpret the reported 30 meV as the nominal vacuum splitting $`2\hbar g`$ for the main comparison. With the original pump law this gives **antibunching** at 520 nm, 0.552 molecular and 0.839 including background. Increasing the assumed hot repump from 0.00125 to 0.00360 per fs gives molecular (observed) values 1.423 (1.152) and 0.221 (0.720) at 520 and 590 nm respectively, inside the quoted intervals. Reading 30 meV as $`\hbar g`$ instead gives 1.333 (1.120) and 0.223 (0.720) without a rate change. These are feasibility tests. The hot-band rate is unconstrained by this calculation.

This is a forward model with illustrative rates chosen to test feasibility. It does not determine the actual hot-band absorption cross section, fit spectra or uniquely identify the mechanism from two coincidences. The predicted interpolation is conditional on the stated pump law.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
