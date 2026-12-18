# Efficient Gibbs-state preparation for practically motivated semidefinite programs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1415](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1415) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A common-fidelity certification SDP has a symmetry-fixed dual mixture. I give Gibbs preparation including nearly dependent templates, the complete scalar extraction budget and a Forrelation reduction separating coherent and classical indexed access at constant accuracy.

The speedup is in the specified value-oracle model. Loading fresh classical arrays can erase it. The Gibbs route is sufficient but an overlap calculation is simpler for this family.

## Sources and relation to previous results

No earlier submission found for this card. I use the established Forrelation separation via a common-pass SDP and give a positive-weight thermal sampler with explicit truncation error.

[Forrelation theorem](https://arxiv.org/abs/1411.5729), [SDP background](https://doi.org/10.22331/q-2018-08-06-79), [classical sparse solver](https://arxiv.org/abs/2609.40302), [structured SDP work](https://arxiv.org/abs/2510.08292).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A two-template fidelity SDP with explicit thermal preparation and an oracle separation. One practically motivated family with full preparation, other solver steps, output cost and an explicit regime with genuine dimension speedup. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
