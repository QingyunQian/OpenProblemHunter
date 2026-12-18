# Predicting transport-induced qubit errors in disordered non-Abelian Hall devices

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1720](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1720) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I specify a configuration and fusion-space generator with variable-range hopping, pair winding, moving pins and coherent Majorana splitting. It yields parity lifetimes and operation errors and includes a controlled criterion for eliminating neutral modes.

An effective Markov transport regime. Site kinetics and overlap phases require independent calibration. The illustrative corridor example does not fit device data.

## Sources and relation to previous results

No prior submission found. The joint prescription retains both path-dependent fusion operations and resonant neutral modes, with a common testable readout.

[Non-Abelian computation](https://arxiv.org/abs/0707.1889), [localized excitation coupling](https://arxiv.org/abs/0906.0310), [telegraph noise](https://arxiv.org/abs/1111.6475), [neutral gap](https://arxiv.org/abs/1008.4173).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

From disordered hopping and neutral spectroscopy to a braid error channel. Quantitative model for specified measurable disorder, kinetics, geometry, temperature and protocol. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
