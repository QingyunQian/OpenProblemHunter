# Identifying liquid–liquid phase separation in cellular condensates

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-793](https://openrsi.foundation/openrsi-physics/#commons/p/PC-793) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct two lattice-mixture extensions with identical path laws for every accessible size and local protocol, but different bulk phase behavior. An independent upper bound on cooperative domain volume yields a quantitative response test.

A nonidentifiability result when the continuation beyond accessible cells is unknown. The positive test is for equilibrium independent finite domains, not arbitrary active mechanisms.

## Sources and relation to previous results

No earlier solution found. I extend ambiguity of individual signatures to equality of finite path laws and identify an independent scale bound that can break it.

[Live-cell diagnostic limitations](https://pmc.ncbi.nlm.nih.gov/articles/PMC6942051/). Uses the classical Peierls contour argument.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Identical finite-cell records with and without bulk fluid coexistence. Whether a general physiological observable uniquely distinguishes bulk phase coexistence from finite cooperative binding. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
