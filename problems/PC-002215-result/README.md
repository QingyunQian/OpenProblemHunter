# PC-2215 · A metallic plane can turn off the plasmon instability but raise the mixed-channel transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effect of metallic proximity screening on superconductivity in two-dimensional SrTiO₃](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2215)

**Full solution**. Analytical comparison in a specified weak-coupling pole and two-shell model. Includes a fixed-sheet-density confinement calculation and a multiband criterion. No unique material-specific shift follows from sheet density and gate distance alone.

For a representative transfer with bare dimensionless repulsion $`u`$, plasmon energy $`\Omega`$ and upper scale $`E`$, the plasmon-only transition exists precisely for $`u^2\log(E/\Omega)>1`$. It decreases under proximity screening on a stated interval. Adding a fixed low-shell attraction permits the opposite sign even at fixed confinement. The loss of oscillator strength alone does not give the sign of the total shift.

The two shells are a model of retardation. It does not predict a Kelvin value for an unspecified oxide well. Polar phonons, frequency-dependent substrate screening, vertex corrections, gap anisotropy and a phase-ordering transition can change quantitative trends.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
