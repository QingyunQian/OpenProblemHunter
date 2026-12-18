# Is the physical vacuum-energy prior flat across the anthropic window?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10591](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10591) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive a branchwise production and measure criterion, a necessary and sufficient fixed-selection TV test and a sharp worst-case likelihood-ratio bound with tail and finite-resolution extensions.

The regulator and pre-observer measure must be specified. The result does not choose them.

## Sources and relation to previous results

No earlier submission found. I apply elementary sharp probability inequalities to connect scan geometry, weighting, selection tails and finite resolution.

[Weinberg-type prior discussion](https://arxiv.org/abs/astro-ph/9908115), [selection sensitivity](https://arxiv.org/abs/2411.07301).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A sharp selection-weighted test for substituting a flat vacuum prior. Population assumptions and distribution-preservation accuracy with the selection factor held fixed. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
