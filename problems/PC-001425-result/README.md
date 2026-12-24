# PC-1425 · A coherent counter with uniform diamond guarantees and a channel-only memory lower bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantum controller dimension and dynamics needed to approximate classical measurement processing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1425)

**Full solution**. Bounded photon-count feedback with specified ports. Every periodic drive table is implemented exactly and every bounded count table admits a Poisson-tail dimension bound. A separate lower bound applies to all stationary finite Markov controllers, not just the counter.

A counter of dimension $`M`$ has uniform diamond error at most twice a Poisson upper tail at $`M`$. Exact dimension $`M`$ suffices for period $`M`$. A sampled Hankel test certifies dimension at least $`\sqrt M/2`$ for small enough error on explicit qubit examples.

The prescribed return port contributes its vacuum dissipator to both models. Couplings do not grow with table length. The lower bound excludes external time-dependent programming or delay-line memory. Optimality of the dimension between the two bounds is not claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
