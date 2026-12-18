# When can mechanical stress fluctuations act as an activation temperature?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1858](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1858) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

An isotropic many-weak-inclusion limit yields exponential deposited work and a common Arrhenius scale under reset and a quadratic threshold law. I bound finite-packet rate errors and derive failure tests for anisotropy, mixtures and persistent loading.

A specified regime, not a universal temperature for sheared glasses. The barrier relation, pulse independence and reset are separately testable.

## Sources and relation to previous results

No earlier issue found. I give an explicit stress ensemble, a barrier-window error bound and an independent slope prediction.

[Elastoplastic review](https://arxiv.org/abs/1708.09194), [mechanical noise](https://arxiv.org/abs/1401.6340), [kick statistics](https://arxiv.org/abs/2101.10688).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A two-component elastic pulse limit with an independently calibrated activation temperature. An existence regime, statistical characterization and first-passage comparison. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
