# Can shifting normal-state magnetic spectral weight raise the d-wave transition temperature?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2032) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A two-antinodal-patch pairing model admits a low-frequency pair-breaking to high-frequency pair-promoting magnetic switch. The exact intrinsic dressed-electron bubble is matched at a common normal temperature by a small level retuning. The transition temperatures split strictly at second order in exchange, with opposite signs about the reference transition.

The model changes momentum selectivity as well as frequency. Both magnetic coupling and reduced pairing strength are held fixed. The result is analytic for sufficiently small exchange. A double-precision Lehmann calculation illustrates it independently. This is not a frequency-only claim for a fixed material.

## Sources and relation to previous results

No earlier submission found for PC-2032. The distinction between favorable and unfavorable spin transfers is established. My result is an explicit microscopic reduced model with exact normal bubble matching and a proof of a strict thermodynamic transition increase.

[Pairing review](https://doi.org/10.1103/RevModPhys.84.1383), [momentum and frequency dependence](https://arxiv.org/abs/1802.08007), [magnetic gap data](https://arxiv.org/abs/1806.10633), [momentum selectivity](https://arxiv.org/abs/2309.00679).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Raising the d-wave transition by a magnetic spectral switch at exactly matched dressed bubble. Existence of the requested microscopic change in a d-wave model, preserving the defined intrinsic susceptibility at a common normal temperature. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
