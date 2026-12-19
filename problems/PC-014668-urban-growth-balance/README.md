# Why cities of different sizes can sustain similar economic growth rates

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14668](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14668) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For positive short-run elasticity and migration response I derive an all-horizon equivalence, C = −θU and a = d + θb. An explicit feedback-dependent example has a level slope 35/32 and every growth slope zero. Changing crowding costs alone breaks the cancellation.

In the original zero-elasticity, independent-innovation example the cancellation does not depend on migration. The new example requires negative shock persistence. I compare both with stochastic urban scaling under income and cost balance. Superlinear capacity productivity, full capitalization of persistent rents, fixed capacities and the common trend remain assumptions. This is a consistency model without an empirical identification claim.

## Sources and relation to previous results

No earlier solution issue found. I derive joint level and multi-horizon restrictions with separately measurable migration and capitalization coefficients.

[Urban scaling background](https://arxiv.org/abs/1301.5919).

[Bettencourt, Urban growth and the emergent statistics of cities (2020)](https://doi.org/10.1126/sciadv.aat8812).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
