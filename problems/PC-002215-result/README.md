# PC-2215 · Gate screening in a two-shell pairing model and a continuum correction to the pole weight

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effect of metallic proximity screening on superconductivity in two-dimensional SrTiO₃](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2215)

**Partial result**. Model-level sign and threshold tests at fixed sheet density, supplemented by a long-wavelength polarization comparison. The dependence of $`T_c`$ on gate distance in a SrTiO3 layer remains open.

For a representative transfer with bare dimensionless repulsion $`u`$, plasmon energy $`\Omega`$ and upper scale $`E`$, the plasmon-only transition exists precisely for $`u^2\log(E/\Omega)>1`$. It decreases under proximity screening on a stated interval. Adding a fixed low-shell attraction permits the opposite sign even at fixed confinement. The loss of oscillator strength alone does not give the sign of the total shift. Both numerical examples use $`u<1`$, where the assumed sharp compressibility pole lies inside the particle-hole continuum of a parabolic band. The predicted rise takes the extra attraction to be unscreened by the gate. The actual long-wavelength random phase approximation puts only a fraction $`2u/(1+2u)`$ of the static screening reduction in its isolated pole.

The two shells are a model of retardation. It does not predict a Kelvin value for an unspecified oxide well. Polar phonons, frequency-dependent substrate screening, vertex corrections, gap anisotropy and a phase-ordering transition can change quantitative trends.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
