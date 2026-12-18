# Recovering local gauge structure from observable nets in Gauss-law theories

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4052](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4052) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct two field extensions with the same observable fixed points, charges, statistics and cone-dependent observable intertwiner spaces. Their smooth local circle actions are distinguished by the fixed algebra of transformations trivial near one point.

Nonuniqueness in a stated algebraic class allowing auxiliary gauge coordinates. No claim of nonuniqueness after imposing minimality or positive-energy spacetime continuity on the enlarged fields.

## Sources and relation to previous results

No earlier submission found. I start from the charged system in the premise and compare two label groups by a support-sensitive invariant without changing the observable data.

[Buchholz and Roberts](https://arxiv.org/abs/1304.2794), [local Gauss law](https://arxiv.org/abs/2301.06543), [AQFT overview](https://arxiv.org/abs/2305.12923).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Two inequivalent local circle actions preserving every observable cone transporter. The nonuniqueness alternative for local gauge actions on electric field extensions, with equivalence specified. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
