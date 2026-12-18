# When does West Antarctic meltwater strengthen or weaken Atlantic overturning?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5190](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5190) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A paired two-basin model yields a response magnitude, first-contact test, permanent-capture condition and robustness margin. One Antarctic pulse advances, delays, prevents or induces collapse as Greenland timing and magnitude vary.

Quantitative reduced-model experiments with illustrative parameters. Regional gains, delays and basin margins require independent calibration for an ocean forecast.

## Sources and relation to previous results

No matching solution issue found. I build on reported timing reversals with a signed transport comparison including post-switch feedback and a margin for uncertainty in delivery.

[Tipping interactions](https://esd.copernicus.org/articles/15/41/2024/), [coupled meltwater experiments](https://research-portal.uu.nl/ws/files/276493065/sciadv.adw3852.pdf).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Signed Antarctic delivery kernels and four distinct overturning outcomes. Conditions for the sign and magnitude of the paired AMOC response, including Greenland forcing and collapse timing in a specified dynamical model. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
