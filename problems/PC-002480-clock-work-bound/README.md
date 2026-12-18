# Viable scalar-field dynamics for recombination-era variations of physical constants

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2480](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2480) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Combining a covariant momentum estimate with a local drift cut bounds the total variation of log alpha. A clock-gradient ratio at most 1.5, endpoint cosine at least one half and integrated fractional braking at most one exclude a 0.01 shift under the stated expansion envelope.

Obstruction alternative only. The benchmark concerns a percent-scale alpha mechanism and unscreened clocks. It does not exclude all solutions to the Hubble tension or infer a required shift from a new fit.

## Sources and relation to previous results

No matching solution issue found. The single-field clock bound motivates a covariant extension to arbitrary field number, transverse forces, drift reversals and a finite budget for negative work.

[Vacher and Schöneberg on recombination and local drift](https://arxiv.org/pdf/2403.02256).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A negative-work budget for recombination shifts with turning scalar fields. Class-specific obstruction using a necessary clock test for the prescribed recombination target. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
