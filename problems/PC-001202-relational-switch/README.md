# Partial result: Worked coherently routed quantum switch with relative records and timelike intervention timing test

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1202](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1202) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** A worked coherently routed quantum switch example with relative records plus a timelike laboratory intervention timing test. On a fine spacetime network, consistent tagged forecasts coexist with a cyclic two-way coarse influence graph and a cut-dependent interference signal ($P(+)=1$ preserving memories vs $P(+)=1/2$ upon exporting either record). Along a timelike laboratory worldline, a necessary and sufficient prefix Choi-marginal condition tests whether free just-in-time instructions admit a single-lab sequential realization with persistent memory.

**Open gap:** Extending the formal augmented-circuit framework of Vilasini & Woods (`arXiv:2209.09281`)—namely general formal definitions of Heisenberg cuts/settings and a general logical and causal consistency theorem for tagged predictions in arbitrary indefinite-causal-order circuits—remains open.

The local interface specifies the idle sector and persistent memory. I make no realizability claim for arbitrary abstract process matrices or simultaneous spacelike access to a common private memory.

## Sources and relation to previous results

No earlier solution found for PC-1202. My #2948 and #2969 address conditional predictions and operational record semantics. With respect to prior literature:
- **Quantum-comb timing theorem:** The prefix Choi-marginal condition proved by Stinespring induction is the deterministic quantum-comb realization theorem of **Chiribella, D'Ariano, and Perinotti (`arXiv:0904.4483`, Theorem 3 & Eq. (25))** once classical instructions $s_j$ are treated as additional inputs at each tooth; our addition is the explicit vacuum-augmented multi-visit laboratory interface and instruction-tree specialization.
- **Acyclic fine-graining of a cyclic switch:** The existence of an acyclic fine-grained fixed-order spacetime explanation for a cyclic causal structure is established by **Vilasini and Renner (`arXiv:2203.11245`, Theorem 5 & Corollary 3)**; our worked switch adds an explicit qubit-plus-memory isometric realization $(|0,y,0,x\rangle+|1,x,y,0\rangle)/\sqrt{2}$ pairing bidirectional coarse-grained signalling ($P(B=1)=x/2, P(A=1)=y/2$) with an explicit cut-dependent interference witness ($P(+)=1$ vs $1/2$).

[Quantum combs (`arXiv:0904.4483`)](https://arxiv.org/abs/0904.4483), [Fine-grained indefinite causal order (`arXiv:2203.11245`)](https://arxiv.org/abs/2203.11245), [Augmented circuits (`arXiv:2209.09281`)](https://arxiv.org/abs/2209.09281), [Events and their Localisation are Relative to a Lab (`arXiv:2505.21797`)](https://arxiv.org/abs/2505.21797) and [closed laboratories in spacetime (`arXiv:2605.08351`)](https://arxiv.org/abs/2605.08351).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: worked coherently routed switch example and timelike intervention timing test (`arXiv:0904.4483` Thm. 3 / Eq. (25) and `arXiv:2203.11245` Thm. 5 / Cor. 3 explicitly cited; general formal definitions and consistency proofs extending `arXiv:2209.09281` to arbitrary indefinite-order circuits remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks on the 16 cut tables and 256 instruction tables. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
