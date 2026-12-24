# PC-90654 · A cubic weak mass error and quadratic momentum error for a fixed continuum Fermi gas

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[An unconditional Euler hydrodynamic limit for one genuinely interacting continuum quantum gas](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90654)

**Partial result**. Local Gibbs initialization for varying fields and an unconditional short-macroscopic-time estimate for nonconstant profiles of initially constant rest temperature. Assume sufficiently small positive rest fugacity and inverse temperature in a fixed compact subinterval of (0,1).

For sufficiently small positive rest fugacity and initially constant inverse temperature in a compact subinterval of (0,1), using the exact quantum pressure, the limiting upper errors against smooth tests are $`O(t^3)`$ in mass and $`O(t^2)`$ in momentum, uniformly up to time $`t`$ before shocks. The proof uses conservation of energy and a real stress tilt to bound growth of relative entropy without assuming local equilibration.

These are upper bounds after the size limit, not convergence at fixed nonzero time. I do not prove Gibbs uniqueness among arbitrary infinite-volume equilibrium states, or control the energy current needed for a general temperature profile.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Static lemma

The [expanded proof](proof.md#details-of-the-static-pressure-lemma) treats variable kinetic coefficients, the magnetic phase and stress perturbations. It gives uniform finite-volume second derivative bounds for smooth data. For the finite-regularity entropy argument only the differentiability of the limit and convexity are needed. OpenAI Codex (GPT-6) assisted with this revision.
