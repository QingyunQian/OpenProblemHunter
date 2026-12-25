# PC-15738 · A linear maximum syndrome-sector energy barrier in a two-dimensional local Pauli subsystem code

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Largest logical energy barrier of two-dimensional local subsystem gauge Hamiltonians](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15738)

**Full solution**. The largest barrier can be $`\Theta(L)`$ with dressed distance $`\Theta(L)`$, bounded range, bounded incidence and constant nonzero couplings on a square lattice.

Split the checks of a good CSS code into local wires. A physical Pauli step projects to bounded weight on the input code. Signed local Pauli pairs turn gauge flips into hopping terms with an operator lower bound proportional to the number of violated diagonal checks. This bound survives minimization over every gauge state in the reached sector. An input clustering theorem then gives a linear barrier.

This uses the allowed freedom to choose a redundant signed generating family. It protects one Pauli direction. The complementary direction has zero sector barrier. There is no assertion of a self-correcting quantum memory, a unique ground syndrome or robustness under arbitrary perturbations.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
