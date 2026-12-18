# Why are ageing fluctuations time-reversible in material time?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1113](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1113) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A detailed-balance barrier population ages irreversibly while degenerate orientation records have reversible finite-dimensional laws in a derived hazard time. I give measurable tests for nonuniform barrier shifts, energy-sensitive probes and cyclic drives.

A microscopic statistical model with identifiable conditions. It does not assert that every measured glass realizes the model.

## Sources and relation to previous results

No prior solution found. The proposed mechanism predicts both clock additivity and signed reversal failures versus jump size, temperature and probe.

[Ageing data](https://arxiv.org/abs/2312.02395), [glass review](https://doi.org/10.1103/RevModPhys.83.587).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An activated structural clock with reversible fluctuations and directional breakdown tests. Derivation and breakdown conditions in a specified microscopic class. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
