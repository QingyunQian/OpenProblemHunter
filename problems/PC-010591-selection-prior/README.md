# Is the physical vacuum-energy prior flat across the anthropic window?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10591](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10591) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I give a branchwise sufficient test and an exact total variation criterion for fixed selection. For arbitrary selection densities the worst-case tolerance η is guaranteed precisely when the ratio of essential extremes is at most [(1+η)/(1−η)]², under positive bounded prior assumptions.

The uniform-field inverse derivative is the known special case. I separate this from branch weights, tails, binned selection and the worst-case converse. Which physical measures and populations meet the bound remains open.

## Sources and relation to previous results

No earlier submission found. I apply elementary sharp probability inequalities to connect scan geometry, weighting, selection tails and finite resolution.

[Weinberg-type prior discussion](https://arxiv.org/abs/astro-ph/9908115), [selection sensitivity](https://arxiv.org/abs/2411.07301).

[Garriga and Vilenkin, Eq. (19)](https://arxiv.org/abs/astro-ph/9908115).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
