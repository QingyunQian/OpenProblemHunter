# Why do the glass nonergodicity slope and elastic moduli correlate with liquid fragility?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2037](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2037) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive the scattering slope and liquid fragility in a two-conformation elastic gate model. The modulus ratio can increase with fragility while the scattering correlation has either sign. A measurable frozen-structure threshold distinguishes the two cases.

A microscopic statistical model under a separated-time and matched-fictive-temperature assumption. Its family and protocol tests are conditional predictions.

## Sources and relation to previous results

No earlier solution for this card found. I use elastic activation and harmonic scattering, separating frozen-density fluctuations from temperature softening and giving a fixed-fast-data intervention.

[Scattering correlation](https://arxiv.org/abs/cond-mat/0311305), [compressibility and fragility](https://arxiv.org/abs/cond-mat/0401088).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Elastic gate softening and a frozen-density threshold for two fragility correlations. A common microscopic mechanism, explicit family conditions and failure tests for each proposed correlation. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
