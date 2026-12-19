# When can mechanical stress fluctuations act as an activation temperature?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1858](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1858) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

An isotropic two-component Gaussian pulse and a circular loading threshold give exponential deposited work. For two equal sources at the same component variance the exact tail is instead an arccosine with finite support, giving 1/2 at the mean barrier versus exp(−1) for the Gaussian limit.

I assume reset between attempts, a quadratic loading barrier and a weak-source limit excluding the near core. No derivation from a real sheared solid is claimed. I credit the known distinction between transient and persistent noise and isolate the added radial law, variance-matched test and weak-source hypotheses.

## Sources and relation to previous results

No earlier issue found. I give an explicit stress ensemble, a barrier-window error bound and an independent slope prediction.

[Elastoplastic review](https://arxiv.org/abs/1708.09194), [mechanical noise](https://arxiv.org/abs/1401.6340), [kick statistics](https://arxiv.org/abs/2101.10688).

[Nicolas, Martens and Barrat, mechanical noise and persistence](https://arxiv.org/abs/1401.6340).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
