# PC-15094 · Flagged charge dephasing gives a percolation formula for topological mutual information and an annealed negativity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-decoherence crossover of topological negativity and mutual information in decohered Abelian topological orders](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15094)

**Partial result**. Finite Abelian quantum doubles under a local channel flagging where a full charge twirl occurred, without reporting the charge or measurement value. Exact finite-size formulas at all strengths, infinite-volume mutual information off criticality and two open plateaus of negativity.

For the square-lattice $`\mathbb Z_N`$ model the Levin-Wen constant jumps from $`\ln N`$ to $`\tfrac12\ln N`$ across bond percolation at $`p=1/2`$. The negativity for a disk is $`\ln\mathbb E N^{b-1}`$, with $`b`$ the number of random clusters visiting the boundary. On a straight periodic cut its constant stays quantized for sufficiently small $`p`$ and sufficiently small $`1-p`$. Separate convergent expansions prove both assertions without a replica continuation.

Partial. The result does not locate the entire negativity transition, evaluate the critical annular crossing observable, or solve unflagged Pauli noise. All logarithms are natural.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
