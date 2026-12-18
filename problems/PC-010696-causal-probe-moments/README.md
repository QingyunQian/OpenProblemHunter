# Which local quantum field channels admit a causal unitary dilation?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10696](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10696) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result:** I formulate a necessary and sufficient GNS / moment-matrix condition on the system net and channel using scalar positive matrices, finite-basis tightness and, for global algebra membership, uniformly contractive polynomial approximation. Because the unknown word table $L$ ranges over words in an alphabet of cardinality $\kappa \ge |B(H)|$ (probe letters plus switch letters) modulo the problem's own switching factorization and commutation relations, Sections 2–3 restate dilation existence in GNS form, so verifying the criterion is in general as hard as constructing a dilation and no concrete channel class is decided by the moment test itself. Separately—using only the switching factorization and spacelike locality axioms, not the moment criterion—Section 5 adapts the PR-box / Tsirelson non-localizability argument to show that a normal unital two-region channel with uniform single-site marginals is separated from every admissible channel by at least $1-1/\sqrt{2}$ in completely bounded norm.

The finite matrix tests require a common schedule of approximation witnesses. No finite stopping rule or equivalence to coupling by a particular Lagrangian is claimed. The proof covers the global von Neumann tensor product convention and states the modification for arbitrary joint Hilbert-space unitaries. The accompanying exact tests illustrate the finite cases only.

## Sources and relation to previous results

No earlier solution issue found for PC-10696. The moment method builds on [Navascués, Pironio and Acín](https://arxiv.org/abs/0803.4290), restating causal dilation existence in GNS form rather than providing an easily checkable condition on $\Phi$. The Section 5 bound uses only the switching factorization and locality axioms (not the moment criterion), adapting the PR-box / Tsirelson obstruction of [Beckman, Gottesman, Nielsen and Preskill](https://arxiv.org/abs/quant-ph/0102043) and [Mandrysch, Simmons and Navascués](https://arxiv.org/abs/2607.12976) (where Eq. (31) gives the PR box and Eq. (36) gives the Tsirelson bound separating realizable from merely causal QFT behaviors) to obtain a model-independent completely-bounded-norm distance $1-1/\sqrt{2}$ directly from the abstract PC-10696 two-order Cauchy switching law and local $M_2$ subalgebras, without assuming free-field dynamics or statistical independence of probe regions.

[Scalar state updates](https://arxiv.org/abs/2106.09027), [factorisation conditions](https://arxiv.org/abs/2511.21644), [causality and realizability](https://arxiv.org/abs/2607.12976), [positive moment matrices](https://arxiv.org/abs/0803.4290) and [causal and localizable operations](https://arxiv.org/abs/quant-ph/0102043).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A partial result giving a GNS / moment-matrix reformulation for exact causal field-probe dilations (verifying the criterion is in general as hard as constructing a dilation) together with a standalone PR-box / Tsirelson completely-bounded-norm exclusion bound using only the switching factorization and locality axioms. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
