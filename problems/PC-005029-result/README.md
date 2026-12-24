# PC-5029 · A one-hexagon Kerr mode with certified off-resonant marker interfaces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Off-resonant topology induced by a trivial stationary mode in a Kerr lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5029)

**Full solution**. A finite open Haldane flake with a self-consistent localized stationary solution. The mode and clean system have trivial signatures at the mode energy, but the occupied flake alone develops two spatial sign transitions across a common off-resonant energy window.

At probe energy $`-6/5`$ and localizer scale $`3/4`$ the occupied half-signature is $`-1`$ at the center and zero at both outer test points. These conclusions persist for energy shifts up to $`1/50`$. The unoccupied half-signature is zero everywhere on the connecting segment throughout that window.

This is a finite localizer statement in the stated sense. The Kerr shift is large relative to the hopping. No infinite-volume Chern phase, dynamical stability or transport claim is needed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
