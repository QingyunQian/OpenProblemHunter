# Reconciling an impending configurational-entropy crisis with non-diverging relaxation times in supercooled liquids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3231](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3231) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The direct entropy bound needs a basin-determined local readout decodable within bounded radius and reversible stochastic local dynamics with fresh noise. I extend it to approximate finite-alphabet decoding using the symbol error probability. Deterministic Newtonian dynamics is excluded.

I compare to point-to-set bounds and mosaic arguments. The direct decorrelation estimate avoids introducing an intermediate length, but yields only a ballistic-type power bound at fixed decoding radius. I do not establish the hypotheses or a positive Kauzmann temperature for three-dimensional molecular liquids.

## Sources and relation to previous results

No matching solution issue found. The argument uses conditional independence and reversibility to obtain an entropy lower bound from structural decorrelation, without assuming a barrier law.

[Landscape thermodynamics and relaxation](https://arxiv.org/abs/2307.10143).

[Montanari and Semerjian, Theorem 1](https://arxiv.org/abs/cond-mat/0603018) and [Bouchaud and Biroli, mosaic argument](https://arxiv.org/abs/cond-mat/0406317).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
