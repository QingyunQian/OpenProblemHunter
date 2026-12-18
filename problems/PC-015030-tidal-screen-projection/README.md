# Gauge-invariant finite-amplitude tidal observables near binary merger

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15030](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15030) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I define a relational screen measurement and an invertible two-radius subtraction of the applied quadrupole. Its weak adiabatic limit gives the static deformability in a specified exterior matching convention. A third shell tests departures.

Nonspinning fluid stars with a regular vacuum buffer and a matched preparation. At finite forcing this is a convention-dependent observable. No numerical-relativity dataset is claimed.

## Sources and relation to previous results

No prior solution issue found. The new step is to calibrate transported angular curvature on proper-distance screens, with an explicit growing-mode nulling operation.

[Tidal response](https://arxiv.org/abs/2604.08679), [Hinderer](https://arxiv.org/abs/0711.2420), [relativistic Love numbers](https://arxiv.org/abs/0906.1366), [horizon comparison](https://arxiv.org/abs/2106.02595).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A two-shell curvature observable for finite binary tides with a static Love calibration. A coordinate-independent extraction from supplied four-geometry data and its perturbative calibration in a specified body class. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
