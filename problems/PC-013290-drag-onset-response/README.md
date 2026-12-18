# Flow timescale that sets the onset of polymer drag reduction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13290](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13290) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Passive material-line histories followed by one fixed-flux tangent problem give the signed contribution of motions to drag onset. A similarity test identifies the one-time regime, while the detectable threshold shifts with concentration even there.

First-order dilute prediction conditioned on a regular statistical response or a common finite protocol. A Reynolds-number cutoff or empirical dominance of one vortex population cannot be universal without the specified similarity data.

## Sources and relation to previous results

No matching solution issue found. I combine the conformation history with a pressure-gradient sensitivity and distinguish detectability from the stretch and sign thresholds.

[Review of polymer drag reduction](https://arxiv.org/abs/1912.11524).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A Newtonian history and friction-response test for dilute polymer onset. The rate-setting motions, conditions for one-time scaling in pipes and channels, and concentration and finite-extension corrections. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
