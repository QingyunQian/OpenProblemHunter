# Quantum readout protocol to extract motional Wigner negativity in levitated optomechanics

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-11833](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11833) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a four-frequency-vector Wigner witness with a finite-window homodyne transfer function including imprecision and in-pulse recoil. At 15 percent efficiency, 60 momentum-variance units of recoil and 200000 trials, the specified calibration budgets give at most one percent false certification and at least 99 percent power for the stated Fock mixture. The positivity null includes arbitrary classical bimodal inputs.

This is a proposed experiment. Numerical settings and error budgets are requirements to verify on an apparatus. The anharmonic trap can generate the initial distribution, while the analysis rotation and readout must be calibrated within explicit tolerances.

## Sources and relation to previous results

No earlier submission found for this card. Pulsed quadrature reconstruction and finite-data testing both predate this work.

[Levitated Wigner reconstruction](https://arxiv.org/abs/1707.07859), [witness background](https://arxiv.org/abs/2102.06193), [ion and particle protocol](https://arxiv.org/abs/2611.27634), [finite-data hypothesis testing](https://arxiv.org/abs/2506.22092) and [an experimental efficiency benchmark](https://arxiv.org/abs/2103.03853).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Four-phase negativity witness with finite recoil and a calibrated one-percent test. Whole protocol-design and quantitative analysis question, using the permitted witness route. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
