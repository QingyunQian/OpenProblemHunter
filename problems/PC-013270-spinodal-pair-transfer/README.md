# A final-state momentum signature of spinodal clumping in heavy-ion collisions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13270](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13270) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give a matched fixed-baryon ensemble in which a distinct-pair harmonic survives radial emission, angular diffusion, compound Poisson rescattering, isospin selection and detector thinning. Its null variance, erasure conditions and a clump-width test follow analytically.

A specified linear tracer regime, not a prediction for a particular beam energy. Pair-dependent losses and correlated backgrounds need a matched cascade calibration.

## Sources and relation to previous results

No prior solution issue found. I use a pair-weighted azimuthal statistic and propagate its amplitude through an explicitly solvable hadronic stage.

[Spinodal signals](https://arxiv.org/abs/nucl-th/0406031), [momentum discrimination](https://arxiv.org/abs/1906.06562), [proton fluctuations](https://arxiv.org/abs/2211.13200).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A proton-pair harmonic with an explicit spinodal transfer through freeze-out and scattering. Existence and detectability of an ensemble momentum statistic for a specified spinodal and no-instability comparison. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
