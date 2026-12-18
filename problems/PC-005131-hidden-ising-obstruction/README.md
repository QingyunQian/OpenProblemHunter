# Local Gibbs approximation of the full state of a noisy geometrically local quantum circuit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5131](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5131) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A unital nearest-neighbor circuit produces a hidden ordered Ising posterior. Opposite rare boundary records force contradictory local energy differences via a partial-flip Gibbs inequality, even for noncommuting approximants. I give an explicit global trace-distance obstruction, a deep-circuit bound and temperature counterexamples.

Excludes vanishing global error with uniformly bounded dimensionless site strength and uniformly summable tails at fixed depth and noise. It does not exclude growing range or inverse temperature. The finite tradeoff is explicit.

## Sources and relation to previous results

No prior issue found. The construction combines an explicit six-layer posterior with a finite quantum Gibbs witness and embeds every fixed bad box size in a single circuit sequence.

[Problem source](https://arxiv.org/abs/2610.00548), [non-Gibbs background](https://www.iamp.org/bulletins/old-bulletins/201204.pdf). Uses ferromagnetic random-cluster domination and quantum strong subadditivity.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A six-layer obstruction to uniformly local quantum Gibbs approximation. A counterexample to general uniform locality, with quantitative size and noise tradeoff, an infinite-temperature regime and normalization-specific monotonicity tests. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
