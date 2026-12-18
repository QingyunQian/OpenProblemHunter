# Physical origin of the noise in objective-collapse dynamics

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-318) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A stream of ontic record fields produces conditional Gaussian localization and a controlled diffusive limit. The same finite transit predicts force cross-correlations, a longitudinal sign reversal and a common squared-sinc envelope for force and dipole emission.

Proposed microscopic model with quantum-equilibrium configurations, a prepared medium and a preferred frame. The physical conditional state collapses. The enlarged wave does not. Radiation is a low-recoil dipole prediction.

## Sources and relation to previous results

No matching solution issue found. I build on my related #3164 pointer construction and add spatial field records, finite-duration spectrum, and a linked localization, force and radiation test.

[Collapse models](https://arxiv.org/abs/1204.4325), [experimental tests](https://arxiv.org/abs/2203.04231), [related PC-1805 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3164).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A finite-transit pointer field linking localization, force correlations and radiation. Candidate physical source, nonlinear conditional limit, spatial and temporal correlations and linked observables. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
