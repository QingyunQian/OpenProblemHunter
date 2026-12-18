# Intrinsic fractional topological order in interacting non-Hermitian Hamiltonians

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2241](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2241) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A toric-code multiplet has zero Riesz-subspace intersection rank with its antiunitary image, while any Hermitian representative would have intersection rank four. A local numerical-range estimate proves stability in a volume-independent ball allowing nonnormal syndrome hopping. The fractional mutual phase is pi.

The invariant concerns one continuously followed spectral multiplet. The stability class preserves total defect number and an antiunitary. The path obstruction alone only requires the antiunitary. This leaves the underlying toric anyon theory Hermitian-realizable in isolation.

## Sources and relation to previous results

No earlier submission found on PC-2241. The toric-code algebra is standard. I distinguish the selected many-body spectral sector by its conjugate intersection and prove stability under the given symmetry constraints.

[Exceptional topology](https://arxiv.org/abs/1912.10048), [exceptional spin liquids](https://arxiv.org/abs/2007.04329), [fractional Hall setting](https://arxiv.org/abs/2005.12635), [topological stability](https://arxiv.org/abs/1001.0344).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A stable fractionalized spectral multiplet with an antiunitary obstruction to Hermitian continuation. Existence with a specified symmetry class and a movable, uniformly isolating contour as allowed in the question. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
