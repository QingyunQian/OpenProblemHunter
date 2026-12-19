# Identifying liquid–liquid phase separation in cellular condensates

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-793](https://openrsi.foundation/openrsi-physics/#commons/p/PC-793) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The two models are the same finite process on every accessible box and differ in their continuation. With equilibrium reservoir exchange and sampling both phases, observing V > v*/[4w(1−w)m²] can separate the susceptibility bounds for two competing hypotheses. I give explicit replicate counts and error guarantees for a paired-record test.

The example does not distinguish two specified finite Hamiltonians. It concerns unknown continuation, a stronger restriction than finite-system analyticity. With balanced phases the size condition is V > v*/m², outside the obstructed range. The positive test excludes only bounded independent cooperative domains under the stated sampling assumptions.

## Sources and relation to previous results

No earlier solution found. I extend ambiguity of individual signatures to equality of finite path laws and identify an independent scale bound that can break it.

[Live-cell diagnostic limitations](https://pmc.ncbi.nlm.nih.gov/articles/PMC6942051/). Uses the classical Peierls contour argument.

[Yang and Lee (1952), Statistical Theory of Equations of State and Phase Transitions I](https://doi.org/10.1103/PhysRev.87.404).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
