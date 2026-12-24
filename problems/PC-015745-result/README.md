# PC-15745 · Anisotropic certainty partners beyond projections and rigidity with a protected tensor factor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Entropic certainty identity and an algebraic index for quantum channels beyond conditional expectations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15745)

**Partial result**. (1) A positive non-expectation construction on the trivial inclusion $`\mathbb C I \subset B(\mathcal H)`$, where every unital channel is trivially an $`N`$-bimodule map and any channel covariant under a group acting transitively on pure states (e.g., ordinary depolarizing $`D_t`$ with partner $`D_t`$, giving $`-2\log(t+(1-t)/d)`$) already satisfies the certainty identity; the skew-transpose map $`\Phi_z`$ is a $`\mathrm{USp}(d)`$-covariant instance of this mechanism, and non-trivial connected inclusions ($`N \neq \mathbb C I, N \neq M`$) remain open. (2) A rigidity result ruling out non-expectation solutions only within the two-parameter family $`(\mathrm{id}_A \otimes D_t, D_s)`$ on $`B(A)\otimes I \subset B(A\otimes B)`$, leaving the general connected-inclusion no-go question open.

Skew-unitary transpose perturbations have exact certainty number $`(d+z)^2`$ with their trace adjoints on $`\mathbb C I \subset B(\mathcal H)`$. Within the two-parameter depolarizing family $`(\mathrm{id}_A\otimes D_t, D_s)`$ on $`B(A)\otimes I \subset B(A\otimes B)`$, constancy forces both channels to erase or both to retain the other factor via an unmatched small-Schmidt-weight logarithm.

In the positive example each summand is separately constant and $`N = \mathbb C I`$ is trivial (so the problem's question for non-trivial connected inclusions $`N \neq \mathbb C I, N \neq M`$ remains open). The number is attached to a channel and the specified partner convention, without a claim of Jones index properties. The rigidity result rules out non-expectation pairs only inside the two-parameter family $`(\mathrm{id}_A\otimes D_t, D_s)`$, not for general $`N`$-bimodule channels on connected inclusions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
