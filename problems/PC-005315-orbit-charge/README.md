# Extension of classical gauge-bundle topological charge to rough distributional fields in the continuum QCD measure

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5315](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5315) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

Assuming joint convergence of charge and orbit record plus uniform integrability, the limiting least squared reconstruction error equals the mean conditional variance D. These hypotheses are not established here for SU(3) QCD. I derive quantitative bounds on classification risk and show explicitly that reversing the two limits in the toy example gives zero instead of a positive residual.

The two deterministic sequences and their mixture illustrate loss of charge despite convergence of the marginal moments. They are not the regulated QCD measure. Whether its continuum limit has a measurable integer charge on the orbit record remains open.

## Sources and relation to previous results

No earlier issue found. The test distinguishes loss of charge in topology from positive conditional variance under the actual limiting ensemble.

[Charge background](https://arxiv.org/abs/hep-th/0404034), [Wilson flow](https://arxiv.org/abs/1006.4518). Uses classical clutching, Stone–Weierstrass and Borel separation.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
