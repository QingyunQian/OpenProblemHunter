# Setting-conditioned multi-agent reasoning in post-quantum Wigner's-friend experiments

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1203](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1203) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Finite operational tests give consistent setting-indexed predictions with an exact rule for transfer through side information. Testing at most two transcript atoms at a time suffices for all stochastic filters. A spectator-safe memory with a decoding left inverse realizes every binary two-input nonsignalling table and yields global record weight $\min(1,2(1-v))$ at isotropic PR visibility $v$.

Access is specified by the protocol. The memory update is information preserving on its image. The argument separately tests supported assignments, extension of particular records, and existence of a common probability law.

## Sources and relation to previous results

No prior solution found for PC-1203. My #2948 concerns quantum cut dependence. The global subdistribution test is shared background. Here the focus is operational theories, nested agent views and post-quantum records.

[Multi-agent paradoxes beyond quantum theory](https://arxiv.org/abs/1904.06247), [augmented circuits](https://arxiv.org/abs/2209.09281), [logical contextuality](https://arxiv.org/abs/2502.03874) and [contextual fraction](https://arxiv.org/abs/1705.07918).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Agent views, a two-atom transfer test and nonsignalling memory encodings. Whole problem under the operational definitions in the question. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
