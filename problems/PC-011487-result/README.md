# PC-11487 · Milestone speed limits from a microscopic return kernel and a memory preparation test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Transport bounds and speed limits from milestoned observations, including underdamped dynamics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11487)

**Full solution**. Bounded last-label statistics for jump processes and Langevin dynamics. Gives conditions for a raw-change bound, a driven comparison bound and a zero-entropy obstruction for uncontrolled memory.

For an equilibrium-preserving evolution, prepare the last milestone conditionally as in equilibrium at the initial microscopic point. With $`\rho`$ the equilibrium maximal correlation between microscopic endpoints and $`A`$ the oscillation of the conditional expected label change, the squared mean change is bounded by $`A^2\Sigma/(1-\rho^2)`$. A forward and physical reverse kernel gives a driven version. The factor needs no gradient of the label and includes odd variables.

The kinetic factors can require a calibrated microscopic model or equilibrium experiment. No inference of total entropy from apparent label irreversibility is assumed. For arbitrary preparation even a reversible three-site chain defeats the raw inequality.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
