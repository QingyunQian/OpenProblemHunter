# A complete state-level criterion for bipartite quantum steering

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12418) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A scalar series of definite integrals of finite matrix functions vanishes exactly on all unsteerable states, including the boundary. I give an explicit dimension-dependent uniform error bound and a setting-count guarantee at positive separation. No measurement list or unknown ensemble is an input to the series.

This addresses the explicit analytical characterization alternative. Equality of a computable real to zero need not be decidable in finite time. I make no claim of a halting algorithm or of practical efficiency at high moments.

## Sources and relation to previous results

No earlier PC-12418 submission found. The support-function method and hidden-state duality are background. The additional step removes both optimizations by a uniform empirical estimate and a compact moment integral. #497 and #1644 concern a different separation problem.

[Steering and the EPR paradox](https://arxiv.org/abs/quant-ph/0612147), [incompatible measurements](https://arxiv.org/abs/2112.06784), [unital qubit criterion](https://arxiv.org/abs/2607.27757) and [Werner threshold](https://arxiv.org/abs/2612.03902).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An absolutely convergent state-only moment criterion for arbitrary POVM steering. Full analytical-characterization alternative of the question in arbitrary finite dimensions. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
