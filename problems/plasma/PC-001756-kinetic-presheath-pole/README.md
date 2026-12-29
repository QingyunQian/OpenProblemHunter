# PC-1756 · A low-frequency growing pole with kinetic, dissipative electrons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001756/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

The slow field-driven branch survives in the matched local Tonks–Langmuir dispersion calculation. For kλD = 0.09, Ti/Te = 0.10, ui/cs = −0.2 and eEλD/Te = −0.003, a disk strictly in the growing half-plane contains a single root for all ion/electron mass ratios ≥1836 and number-conserving electron relaxation rates from 0 to 0.04 ωpi. For protons at the upper rate ω/ωpi ≈ 0.090242 + 0.003557i. A weaker field of −0.001 gives Boltzmann growth but kinetic proton damping.

## Reproduction

Run `python3 -B verify.py` with NumPy, SciPy and mpmath (tested with mpmath 1.3.0). The interval inequalities establish the root count. The remaining tables and integral checks are floating-point results.

## Sources and scope

[Sheridan and Baalrud, Physical Review E 96, 053201 (2017), Sections IV–V, Eqs. (15)–(21)](https://plasmatheory.engin.umich.edu/wp-content/uploads/sites/519/2021/01/SheridanPRE2017.pdf) · [Baalrud et al., review and open question](https://arxiv.org/abs/1911.06424)

Temporal local kinetic stability result under the stated ion closure. The root bound applies to the derived local dispersion, not to the full inhomogeneous initial-boundary-value problem. There is no claim of a global discharge eigenmode, an experimental observation or an absolute instability.

Text and original data CC BY 4.0. Code Apache-2.0.
