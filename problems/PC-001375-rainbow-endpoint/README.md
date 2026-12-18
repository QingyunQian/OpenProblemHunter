# Necessity of a frustration-free local parent for exact scar manifolds

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1375](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1375) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

In the open XX, YY, ZZZ chain of Langlett et al., any proper invariant span containing a rainbow scar has a strictly larger support intersection whenever the interval range is at most half the chain. A free endpoint would propagate through every bond if that intersection were invariant and equal to the span.

The Hamiltonian and scars are known. The obstruction is exact for every completion of the scar list. Thermal behavior elsewhere has the usual numerical status of the local model in Fig. 2(b), without a theorem of strong ETH.

## Sources and relation to previous results

No earlier solution issue found. I use the published local rainbow model to prove a range lower bound for every proper invariant completion, avoiding an assumption about the number of scars.

[Langlett et al., Eq. (3) and Fig. 2(b)](https://arxiv.org/pdf/2107.03416), [commutant approach](https://arxiv.org/abs/2209.03377).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A free endpoint excludes finite-range frustration-free parents for the complete rainbow scar span. Counterexample to necessity for the complete designated manifold, in physical chain order. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
