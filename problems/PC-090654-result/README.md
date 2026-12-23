# PC-90654 · A cubic weak mass error and quadratic momentum error for a fixed continuum Fermi gas

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[An unconditional Euler hydrodynamic limit for one genuinely interacting continuum quantum gas](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90654)

**Partial result**. Local Gibbs initialization for varying fields and an unconditional short-macroscopic-time estimate for nonconstant profiles of initially constant rest temperature. The gas is interacting at fixed positive fugacity.

With the exact quantum pressure, the limiting upper errors against smooth tests are $`O(t^3)`$ in mass and $`O(t^2)`$ in momentum, uniformly up to time $`t`$ before shocks. The proof uses conservation of energy and a real stress tilt to bound growth of relative entropy without assuming local equilibration.

These are upper bounds after the size limit, not convergence at fixed nonzero time. I do not prove Gibbs uniqueness among arbitrary infinite-volume equilibrium states, or control the energy current needed for a general temperature profile.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
