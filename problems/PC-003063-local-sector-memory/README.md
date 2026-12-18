# Local detectability of nonlocal symmetry sectors in fragmented spin chains

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3063) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A commutator equation and constrained preparation tests give a necessary and sufficient limit criterion without energy eigenvectors. I construct irreducible sectors that cannot have a bounded-depth basis but admit shallow states, with a two-site signal of at least $1-4H_0/(L+1)$ for $H_0$ vacancies. At fixed particle number the labels instead disappear from every bounded window.

The dense separation holds for every state in the two blocks including stationary ensembles. The Hamiltonian at the test point is solvable. The criterion makes no assumption of chaos and gives no uniform complexity guarantee.

## Sources and relation to previous results

No earlier solution was found for this card.

[Hilbert space fragmentation and commutant algebras](https://arxiv.org/abs/2109.00548), [superoperator method](https://arxiv.org/abs/2309.15167), [commutant and polynomial methods](https://arxiv.org/abs/2601.00294) and [Quantum Fragmentation](https://arxiv.org/abs/2604.06461) for the algebraic and entangled-basis background.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Local memory certificates and mobile Bell pairs in irreducible fragmented sectors. Whole problem under the operational definitions in the question. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
