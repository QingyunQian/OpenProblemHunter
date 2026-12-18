# Past null geodesics across phase interfaces in recycling inflation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10590](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10590) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The total null affine length is a positive series of phase integrals weighted by products of wall Doppler factors divided by expansion factors. I give the matching correction to the BGV average and a geometric cancellation example.

The counterexample concerns the stated kinematic inference. A particular vacuum-transition dynamics may constrain boosts further. Resetting observer congruences is physically distinct from relabeling a common congruence.

## Sources and relation to previous results

No earlier submission found. The matched criterion separates true wall transport, changes of reference congruence and a coordinate change.

[BGV](https://arxiv.org/abs/gr-qc/0110012), [matched bubble calculation](https://arxiv.org/abs/1403.1599).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A matched null-frequency series and the interface term in the expansion average. Determine whether interior expansion implies the BGV premise and how matched crossings affect affine length. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
