# PC-1425 · A coherent counter with uniform diamond guarantees and a channel-only memory lower bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Quantum controller dimension and dynamics needed to approximate classical measurement processing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1425)

**Partial result**. Covers only photon-count feedback where a count-indexed table sets the drive amplitude $`u_j`$ on one fixed Hamiltonian $`G`$. Every periodic drive table of period $`M`$ is realized with dimension $`M`$ and bounded count tables admit a Poisson-tail dimension upper bound ($`M`$), while a sampled Hankel lower bound gives dimension at least $`\sqrt M/2`$ on explicit qubit examples for errors below an unevaluated instance-dependent threshold $`\sigma_{\min}(H)/M`$. The upper and lower bounds do not match.

A counter of dimension $`M`$ has uniform diamond error at most twice a Poisson upper tail at $`M`$. Exact dimension $`M`$ suffices for period $`M`$. A sampled Hankel test certifies dimension at least $`\sqrt M/2`$ for small enough error on explicit qubit examples.

The prescribed return port contributes its vacuum dissipator to both models. Couplings do not grow with table length. The lower bound excludes external time-dependent programming or delay-line memory, holds only for errors below the unevaluated instance-dependent threshold $`\sigma_{\min}(H)/M`$, and does not match the upper bound (dimension $`M`$ vs $`\sqrt M/2`$).

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
