# Distinguishing mechanisms of yielding at shear start-up

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9755](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9755) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive three endpoint survival laws for axial elastic propagation and compare them with a directed front at matched disorder and strain. A prior soft-mode test separates the trigger from growth. Conditional survival and an extensive slip budget specify when the mechanisms can describe the same failure.

Analytic comparison of specified mechanisms. The contiguous one-ended reduction is distinct from the multi-site approximation of Pollard and Fielding. No universality assignment to a particular glass is assumed.

## Sources and relation to previous results

No earlier solution issue found. I build on the elastic transfer picture, adding a matched intervention, a strength-endpoint trichotomy and conditional tests for coincidence with fold-triggered yielding.

[Pollard and Fielding](https://arxiv.org/abs/2103.06782), [disorder and brittle yielding](https://arxiv.org/abs/1803.11502), [directed percolation](https://arxiv.org/abs/cond-mat/0001070), [mobile clusters](https://arxiv.org/abs/1702.03225).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Seed interventions separating elastic line growth, directed spreading and a collective fold. Matched comparison, discriminating statistics and explicit coexistence conditions in athermal quasistatic start-up. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
