# PC-14041 · Sharp density branches with maximal history interference in an isolated charge-conserving chain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do complexity-based branch criteria reproduce the decoherence of hydrodynamic variables?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14041)

**Negative result**. Neither complexity criterion ensures the two requirements together. I analyze the product-reference minimization explicitly and give a history obstruction independent of the cost.

Every near-minimizer of Weingarten's product-reference functional on a balanced block cat has two dominant density branches. They are also a good Taylor–McCulloch pair. Nevertheless, a bounded nearest-neighbor Hamiltonian produces an off-diagonal density history term tending to $`-1/4`$, of normalized modulus one. The two paths each have diagonal weight tending to $`1/4`$.

This refutes an unrestricted implication from locality and conservation. The interference time can be very long. There is no claim that chaotic chains on diffusion times behave this way. For a bare-vacuum objective the history obstruction still applies, but I do not identify its optimizer.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
