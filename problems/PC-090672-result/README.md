# PC-90672 · Tail-spin localization throughout the sub-avalanche interval via a two-resolvent estimate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Poisson level statistics of the Quantum Sun model for every coupling below the avalanche threshold α = 1/√2](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90672)

**Partial result**. Milestone 2 on the original Quantum Sun Hamiltonian. The argument treats every $`0<\alpha<1/\sqrt2`$ and any fixed bath.

For $`r=\sqrt2\,\alpha<1`$, the expected eigenbasis average of the probability outside the best tail configuration from site $`\ell`$ is at most $`C\ell^2 r^\ell`$, uniformly in the final size. This proves (L), including the entire interval above 1/2 below the proposed avalanche threshold. For $`2r<1`$ we also obtain a version uniform over eigenvectors.

The result concerns eigenvectors in the sense of (L). It does not give the Poisson point process (P), nor does it treat the critical coupling.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
