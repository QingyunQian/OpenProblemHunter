# Generally covariant continuous spontaneous localization that preserves Hadamard states

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14693](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14693) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A spacetime Gaussian record of a chosen smeared Klein–Gordon observable gives a consistent continuous collapse law. I compute the posterior concentration and show directly that the singular two-point contraction cancels against the normalization for every finite exposure and signal. Renormalized stress is defined along the conditional histories.

The construction supplies covariant test functions and scalar exposure data. It is smeared and nondemolition within an exposure zone. It does not impose point-locality of each infinitesimal state update or derive the exposure from the metric alone.

## Sources and relation to previous results

No earlier solution found for PC-14693. Gaussian reduction operators and discrete Hadamard questions are prior work. The contribution is a consistent continuous spacetime record with a pathwise regularity proof.

[Covariant reduction and Hadamard condition](https://arxiv.org/abs/1708.09371), [semiclassical initial data](https://arxiv.org/abs/2205.11671), [surface Hadamard condition](https://arxiv.org/abs/2406.01498).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Foliation-independent continuous localization with conditional Hadamard regularity. A continuous law for the chosen smeared observable on a fixed globally hyperbolic spacetime, with no preferred slicing and a specified Hadamard initial class. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
