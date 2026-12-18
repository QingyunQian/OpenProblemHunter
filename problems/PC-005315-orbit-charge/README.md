# Extension of classical gauge-bundle topological charge to rough distributional fields in the continuum QCD measure

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5315](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5315) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a specified rough Wilson-orbit completion I give a necessary and sufficient mixed-moment reconstruction criterion. Overlapping limiting charge slices give a quantitative obstruction, realized by shrinking SU(2) clutching bubbles in SU(3) over a rough background.

An obstruction under specified measure conditions. I do not assume or claim that the physical QCD measure has the example's bubble weights.

## Sources and relation to previous results

No earlier issue found. The test distinguishes loss of charge in topology from positive conditional variance under the actual limiting ensemble.

[Charge background](https://arxiv.org/abs/hep-th/0404034), [Wilson flow](https://arxiv.org/abs/1006.4518). Uses classical clutching, Stone–Weierstrass and Borel separation.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A mixed-observable criterion and a bubbling obstruction to an orbit charge. The specified-conditions obstruction option, with a joint regulator limit, smooth agreement test and quantitative reconstruction criterion. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
