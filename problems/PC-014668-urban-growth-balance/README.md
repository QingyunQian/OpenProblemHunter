# Why cities of different sizes can sustain similar economic growth rates

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14668](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14668) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

An explicit stationary-deviation model gives a superlinear conditional output law and equal expected log growth at every horizon despite productivity-induced migration. I derive the slope departures under persistent shocks and employment adjustment.

A sufficient mechanism for fixed boundaries and stated production, outside-option and innovation assumptions. No fit to a specific urban system is claimed.

## Sources and relation to previous results

No earlier solution issue found. I derive joint level and multi-horizon restrictions with separately measurable migration and capitalization coefficients.

[Urban scaling background](https://arxiv.org/abs/1301.5919).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Migration and rent feedback with superlinear levels and size-independent growth at every horizon. A dynamics consistent with the two regularities, measurable conditions and tests of breakdown. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
