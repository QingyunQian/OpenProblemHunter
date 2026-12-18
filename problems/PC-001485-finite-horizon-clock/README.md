# Horizon encoding of a relational scale-factor clock in de Sitter quantum mechanics

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1485](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1485) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A finite horizon subspace carries an additive clock constraint. Conditional wavelength and frequency laws and independent probe phases reproduce flat-slicing scale-factor evolution over a quantified pre-recurrence interval.

An explicit single-patch encoding under the central dogma. It requires a correlated state, fixes a reference slicing and does not posit a global monotone time operator.

## Sources and relation to previous results

No earlier issue found. I combine finite history-state conditioning with explicit de Sitter dilation, probe calibration and joint finite-entropy and clock-error budgets.

[Landscape clocks](https://arxiv.org/abs/2205.09772), [static patch complexity](https://arxiv.org/abs/2508.10093), [observer clocks](https://arxiv.org/abs/2206.10780). Uses Page–Wootters conditioning.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A finite horizon hand calibrated by the de Sitter dilation and spectator phases. A finite relational horizon clock and conditioned bulk observables in a single vacuum. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
