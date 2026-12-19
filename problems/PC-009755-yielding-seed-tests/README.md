# Distinguishing mechanisms of yielding at shear start-up

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9755](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9755) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

With m independent corridors, the conditional probability of a spanning failure is 1−(1−S_L)^m when a span supplies sufficient slip. I give the endpoint classification and a dependence-sensitive extension. With at most d dependent neighbors per corridor, m S_L/(d+1) → ∞ suffices for a likely span.

The original complement referred to no span. I now distinguish this from sample failure and show exactly how locked corridors can invalidate the independent-trial prediction. The underlying kick product and trigger average are credited to Pollard and Fielding. The matched comparison and endpoint predictions refer to specified closures and remain unvalidated in particle or elastoplastic simulations.

## Sources and relation to previous results

No earlier solution issue found. I build on the elastic transfer picture, adding a matched intervention, a strength-endpoint trichotomy and conditional tests for coincidence with fold-triggered yielding.

[Pollard and Fielding](https://arxiv.org/abs/2103.06782), [disorder and brittle yielding](https://arxiv.org/abs/1803.11502), [directed percolation](https://arxiv.org/abs/cond-mat/0001070), [mobile clusters](https://arxiv.org/abs/1702.03225).

[Pollard and Fielding, Eqs. (28)–(33)](https://arxiv.org/abs/2103.06782).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
