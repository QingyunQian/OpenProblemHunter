# Past null geodesics across phase interfaces in recycling inflation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10590](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10590) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I derive a matched null-frequency series, distinguish a change of observers from a coordinate boost, and give a sufficient conditional moment test for dependent transitions. The de Sitter construction illustrates a reset of the reference congruence only.

I withdraw the claim that the example settles recycling. The revised text relates the normalization products to Vilenkin and Zhang, Sec. IV, and states which estimates require actual junction dynamics. I supply neither a thermalizing bubble solution nor a physical divergent trajectory.

## Sources and relation to previous results

No earlier submission found. The matched criterion separates true wall transport, changes of reference congruence and a coordinate change.

[BGV](https://arxiv.org/abs/gr-qc/0110012), [matched bubble calculation](https://arxiv.org/abs/1403.1599).

[Vilenkin and Zhang, Sec. IV, Eqs. (32)–(39)](https://arxiv.org/abs/1403.1599).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
