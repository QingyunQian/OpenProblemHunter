# Direction of energy transfer between dark matter and dark energy

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12161](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12161) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct two covariant interacting mixtures with opposite sign-definite transfers, identical total stress pointwise and equal cold density today. Even the comoving fractional cold contrast and its growth coincide. Two independent absolute cold density measurements would distinguish the signs.

An identifiability result for the broad interacting fluid class. It uses a clustering constant-pressure component and a common geodesic velocity. It does not imply degeneracy within every parametric fit.

## Sources and relation to previous results

No matching solution issue found. I add an explicit opposite-sign pair anchored at a common present density, with a local perturbation prescription preserving fractional cold growth.

[Dark degeneracy](https://arxiv.org/abs/1911.02618), [interactions review](https://arxiv.org/abs/1603.08299), [conditional fits](https://arxiv.org/abs/2609.03062).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Opposite dark transfers with identical comoving growth and present cold density. Sign identifiability from expansion and growth under variation of the transfer law and fluid description. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
