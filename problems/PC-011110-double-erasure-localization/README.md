# Which bipartite measurements can be localized with finite entanglement?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11110](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11110) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result:** Reshape a rank-one refinement of the effects into a single matrix. Exact finite localization with a pure resource and rank-one local measurements is equivalent to two quadratic erasure identities on this matrix, with the least passing rank equal to the pure resource cost in Schmidt rank. I prove explicit local record upper bounds $u=(ar)^2+(k-1)d^2$ and $v=(br)^2+(k-1)d^2$ at fixed rank $r$ (including stochastic joint decoding) and a finite passing bound $r \le b d^N$ for full-rank effects via inverse depolarization.

Scope and limitations: this double-erasure condition is an equivalent restatement of the existence of a pure-resource protocol with rank-one local measurements, quantifies over an unbounded Schmidt rank $r$, leaves the real quantifier-elimination tests uncomputed for any $r$, and cannot certify that a measurement is non-localizable (e.g., it does not decide which rank-one PVMs are localizable). Thus it is not an explicit necessary-and-sufficient condition directly on $M_c$; the new contributions are the reformulation, the record bounds, and the full-rank sufficiency bound. The port protocol is used as an established primitive.

## Sources and relation to previous results

No earlier submission found for PC-11110. I use the known local vector contraction and port teleportation ideas. The criterion is formulated on refinements of arbitrary effects with record bounds and a reconstruction from singular spaces.

[Classification](https://physics.aps.org/featured-article-pdf/10.1103/PhysRevX.15.021013), [bounded Schmidt PVMs](https://arxiv.org/abs/2601.02660), [exact localization obstructions](https://arxiv.org/abs/2609.40228), [instantaneous measurements](https://arxiv.org/abs/1101.1065), [port teleportation](https://arxiv.org/abs/1809.10751).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A double-erasure reformulation, record bounds, and full-rank sufficiency bound (partial result) for finite-entanglement localization of bipartite POVMs, establishing record bounds and interior sufficiency rather than an explicit rank-free necessary-and-sufficient condition on $M_c$. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
