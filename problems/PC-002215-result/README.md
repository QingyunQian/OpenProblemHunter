# PC-2215 · Gate screening in a two-shell pairing model and a continuum correction to the pole weight

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effect of metallic proximity screening on superconductivity in two-dimensional SrTiO₃](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2215)

**Partial result**. Model-level sign and threshold tests at fixed sheet density, supplemented by a long-wavelength polarization comparison. The dependence of $`T_c`$ on gate distance in a SrTiO3 layer remains open.

With $`u=\nu_{\rm total}V_d`$, the singlet shell equation uses $`u/g`$ for $`g`$ equivalent flavours. Pole-only pairing requires $`u^2\log(E/\Omega)>g`$. For spin degeneracy two and $`E/\Omega_0=50`$, $`u_c\simeq0.741804`$. Lowering $`u`$ from 0.9 to 0.3 turns off the already small $`T_c/\Omega_0\simeq4.32\times10^{-11}`$. With fixed background attraction 0.22, lowering $`u`$ from 0.1 to 0.03 raises that ratio from 0.004965 to 0.008995. Both examples use a phenomenological pole inside the particle-hole continuum. The actual isolated long-wavelength RPA pole accounts for a fraction $`2u/(1+2u)`$ of the static drop.

The two shells are a model of retardation. It does not predict a Kelvin value for an unspecified oxide well. Polar phonons, frequency-dependent substrate screening, vertex corrections, gap anisotropy and a phase-ordering transition can change quantitative trends.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
