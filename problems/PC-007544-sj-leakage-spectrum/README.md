# Physical origin of the untruncated causal-set entanglement volume law

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7544](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7544) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Compression of the SJ complex structure gives an exact block test. I bound entropy on both sides by a statistic of lost norm and near-center singular values, and give a necessary and sufficient invisibility criterion for a specified class of probes.

The scaling criterion applies per realization. It does not assume universal spectral statistics for random diamonds. Center directions require a prescription. An operational continuum cutoff needs extra input.

## Sources and relation to previous results

No prior solution issue found. I use the Gaussian spectral formalism to give a two-sided test involving both ends of the compression spectrum and distinguish exact redundancy from restricted probe access.

[Spacetime truncation](https://arxiv.org/abs/1611.10281), [sprinkling fluctuations](https://arxiv.org/abs/2111.05879), [spectral treatment](https://arxiv.org/abs/2602.16782).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An intrinsic leakage spectrum and two-sided entropy scaling test for causal sets. Physical contribution of the extra modes, intrinsic tests of redundancy and entropy scaling, and the ambiguity of continuum projection. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
