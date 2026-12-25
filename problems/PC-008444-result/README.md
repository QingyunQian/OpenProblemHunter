# PC-8444 · Conditional harmonics of a nine-level vortex model and a trivial spectral mimic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Subgap harmonic emission from a vortex-bound Fu–Kane Majorana mode](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8444)

**Partial result**. A conditional nine-level projection for a circular vortex and a flat-top pulse. The level spacing, dipole integrals, reset and background weight are assumed. A microscopic Fu–Kane BdG calculation of them remains open.

With all nine subgap levels and spin-four matrix elements, the third and fifth dipole power ratios are 0.01775 and 0.00000603 at drive coefficient 0.9. The spin algebra makes these normalized ratios independent of spin at fixed generator coefficient. With constant adjacent matrix elements matched to the old central vertex, the third ratio changes from 0.06876 for five levels to 0.01196 for nine. At weight ten the background/core amplitude ratio at the first line is 1.115, so only harmonics 3 and 5 show separation for the spin-four example. Deleting the zero-state links kills the cold core response. A trivial pair can mimic the normalized spin spectrum.

A projected electric dipole model with specified parameters. They are not inferred from any sample. The conclusions do not require every vortex to have these matrix elements. No assertion of a universal power, topology witness or experimental detection. The field is the screened local field.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
