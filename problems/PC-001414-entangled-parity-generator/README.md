# Learning a flagged hidden-Pauli source's Bell-output law (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1414](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1414) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** Exhibits one explicit flagged hidden-Pauli entangled source family whose two-copy Bell-output law is learned and compiled into a zero-additional-copy generator using $O(n)$ two-copy Bell measurements plus classical linear algebra over $\F_2$ (advantage coming from coherent two-copy quantum memory rather than from a quantum deep or Boltzmann model), while any learner without quantum memory requires $\Omega(2^{n/2})$ adaptive single-specimen calls.

**Relation to Chen, Cotler, Huang, and Li (`arXiv:2111.05881`, Sec. 5).** Theorem 5.5 and Corollary 5.9 of `arXiv:2111.05881` already prove an $\Omega(2^n)$ lower bound for memoryless learners distinguishing the maximally mixed state $I/2^n$ from $(I+P)/2^n$ (uniform random nonidentity Pauli $P$), against $O(n)$ Bell sampling with quantum memory. We explain precisely what our flagged generative variant adds (Bell-flag entanglement per specimen and a reusable generative target within TV $1/5$ requiring zero extra copies after training) and why our simpler linear-hybrid proof yields $\Omega(2^{n/2})$ rather than $\Omega(2^n)$.

## Sources and relation to previous results

No earlier submission found on PC-1414. Builds directly on:
- S. Chen, J. Cotler, H.-Y. Huang, and J. Li, *Exponential separations between learning with and without quantum memory*, [arXiv:2111.05881](https://arxiv.org/abs/2111.05881), Sec. 5 (Theorem 5.5 and Corollary 5.9).
- H.-Y. Huang, M. Broughton, J. Cotler, S. Chen et al., *Quantum advantage in learning from experiments*, [arXiv:2112.00778](https://arxiv.org/abs/2112.00778).
- H.-Y. Huang, R. Kueng, and J. Preskill, *Information-theoretic bounds on quantum advantage in machine learning*, [arXiv:2101.02464](https://arxiv.org/abs/2101.02464).
- H.-Y. Huang, M. Broughton, N. Eassa, H. Neven et al., *Generative quantum advantage for classical and quantum problems*, [arXiv:2509.09033](https://arxiv.org/abs/2509.09033).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; revision 1 relabeled the submission as a partial result and added explicit citation and comparison with Chen, Cotler, Huang & Li (`arXiv:2111.05881`, Sec. 5); revision 2 removed the mismatched background arXiv identifier and verified all remaining arXiv identifiers directly against arXiv metadata (`2111.05881`, `2112.00778`, `2101.02464`, `2509.09033`).

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
