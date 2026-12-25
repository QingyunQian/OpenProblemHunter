# PC-5636 · Exact finite-data ambiguity of a magnetic linear term even at fixed phonon background and spin entropy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic residual linear specific heat of EtMe3Sb[Pd(dmit)2]2](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5636)

**Negative result**. The inference question. Under a broad positive magnetic spectrum with any continuous positive interval, finite calorimetry cannot require a nonzero intercept, even with exact subtraction. I derive competing low-temperature laws and an explicit resolution bound.

A constant low-gap density produces a linear term. Replacing it below a cutoff by a nodal density changes every measured $`C/T`$ above ten times the cutoff by at most 0.00127 percent of that linear coefficient. I show how to cancel even this difference at any finite set of temperatures while preserving positivity and total spin entropy. The actual leading term is therefore not determined by such data without spectral restrictions.

This tests what the data force. It neither assigns a measured intercept nor proves that the clean crystal has independent localized levels. Exact matching assumes a physically admissible continuous-spectrum fit with positive weight on an interval. A theory imposing known low-energy dispersion down to zero gives more information.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
