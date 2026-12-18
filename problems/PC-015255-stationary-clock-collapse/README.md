# A geometric threshold for collapse of two stationary spacetime branches

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15255) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A comparison of stationary clock gradients registered to the same physical grid gives an invariant dimensionless separation. I construct a normalized stochastic law whose coherence exponent is this separation and whose single-run posterior drifts give Born-weight localization. The e-fold time tends to $\hbar/E_\Delta$, while unmarked isometry classes cannot give the translation test.

The grid and the stochastic law are explicit physical assumptions. This is a stationary phenomenological model, with a quantitative error estimate for the Newtonian limit, and makes no claim that the Einstein equations imply collapse.

## Sources and relation to previous results

No earlier issue found for PC-15255. The Newtonian field-difference functional and stochastic localization are prior ideas. Here I combine a physically registered stationary comparison, an identification obstruction and explicit multi-branch posterior dynamics.

[Diósi on the conjectured rate](https://arxiv.org/abs/2111.04604), [collapse effectiveness](https://arxiv.org/abs/2406.18494) and [post-Newtonian collapse model](https://arxiv.org/abs/2605.12172).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A relational clock-gradient threshold and a stationary collapse process. Whole stationary comparison and weak-field matching question with a specified physical reference system. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
