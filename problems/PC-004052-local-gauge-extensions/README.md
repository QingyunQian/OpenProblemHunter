# Recovering local gauge structure from observable nets in Gauss-law theories

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4052](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4052) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

Two auxiliary extensions preserve the observable transporter data and differ by a point-stabilizer test. Neither supports the natural strongly continuous translation implementation in a gauge-invariant vacuum representation with nonzero label excitations. This is a limitation of a weak algebraic class.

I withdraw the inference about intrinsic reconstruction from Gauss-law data. The construction also works for localizable charges. I relate the example to Strocchi and give a direct orthogonality obstruction explaining why these extensions do not decide uniqueness for a class tied to flux and positive-energy dynamics.

## Sources and relation to previous results

No earlier submission found. I start from the charged system in the premise and compare two label groups by a support-sensitive invariant without changing the observable data.

[Buchholz and Roberts](https://arxiv.org/abs/1304.2794), [local Gauss law](https://arxiv.org/abs/2301.06543), [AQFT overview](https://arxiv.org/abs/2305.12923).

[Strocchi, Local Gauss law and local gauge symmetries in QFT, §2](https://arxiv.org/abs/2301.06543).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
