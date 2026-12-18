# Bulk identification of typical energy eigenstates of nonextremal AdS black holes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-6454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6454) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I filter boundary-source bulk caps using the gravitational time-translation charge and resolve degeneracies with a common gluing frame. The construction gives a pure ray and a two-branch detector response, with an error controlled by the spectral gap and cap overlap.

An operational nonperturbative prescription in a fixed exact holographic theory. It requires full source access and potentially exponential times. Coarse exterior geometry alone cannot supply these data.

## Sources and relation to previous results

No matching solution issue found. Beyond counting the span or preparing a window I give a ray-level prescription including exact degeneracies, finite filter errors and a bounded probe functional.

[Microcanonical path integrals](https://arxiv.org/abs/1808.00394), [black-hole microstate detection](https://arxiv.org/abs/2510.06309), [bulk quantum issues](https://arxiv.org/abs/2201.03096).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A level-resolved AdS cap with a probe error bound and a multiplicity prescription. Bulk identification of a sampled eigenstate and computation of state-sensitive probe response, given exact AdS amplitudes. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
