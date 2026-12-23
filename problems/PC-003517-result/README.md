# PC-3517 · A shrinking wall strip and a moving horizontal band necessary for super-classical steady heat flux

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can exact no-slip convection states transport heat faster than the one-third power law?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3517)

**Partial result**. A necessary condition for any putative faster power in either dimension, with constants uniform in the horizontal periods. It concerns where nonlinear momentum transfer must occur.

Write $`N=Nu`$ and $`R=Ra`$. Along any sequence with $`N\ge cR^{1/3+\epsilon}`$, each plate separately must have integrated velocity dissipation at least $`c'\mathrm{Pr}\,N^3`$ within distance $`C\sqrt R\log R/N^2`$. The positive flux from the inertial Stokes response on horizontal frequencies between $`c'N^2/\sqrt R`$ and $`C R^{1/4}\sqrt N`$ is at least a fixed fraction of $`N`$ there, tested in the thermal layer. The dissipation estimate has no logarithmic loss in magnitude.

This gives an obstruction and diagnostic for faster steady branches. It neither constructs such a branch nor excludes concentration in the indicated strips.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
