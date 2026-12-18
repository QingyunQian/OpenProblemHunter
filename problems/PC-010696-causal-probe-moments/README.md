# Which local quantum field channels admit a causal unitary dilation?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10696](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10696) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a necessary and sufficient condition on the system net and channel using scalar positive matrices, finite-basis tightness and, for global algebra membership, uniformly contractive polynomial approximation. The construction recovers a single normal spatial representation for all switch functions. A two-region channel with uniform individual marginals is separated from every admissible channel by at least $1-1/\sqrt{2}$ in completely bounded norm.

The finite matrix tests require a common schedule of approximation witnesses. No finite stopping rule or equivalence to coupling by a particular Lagrangian is claimed. The proof covers the global von Neumann tensor product convention and states the modification for arbitrary joint Hilbert-space unitaries. The accompanying exact tests illustrate the finite cases only.

## Sources and relation to previous results

No earlier solution issue found for PC-10696. The moment method and the nonlocal-box obstruction have precedents cited below. The criterion combines the full switching relations with recovery of the prescribed system representation and global algebra membership.

[Scalar state updates](https://arxiv.org/abs/2106.09027), [factorisation conditions](https://arxiv.org/abs/2511.21644), [causality and realizability](https://arxiv.org/abs/2607.12976), [positive moment matrices](https://arxiv.org/abs/0803.4290) and [causal and localizable operations](https://arxiv.org/abs/quant-ph/0102043).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A positive moment criterion for exact causal field-probe dilations. The full necessary and sufficient condition for the exact switching, locality and microcausality axioms in the question. No further axioms on probe dynamics or vacuum structure are assumed. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
