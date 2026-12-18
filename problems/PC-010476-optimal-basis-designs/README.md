# Minimum number of bases for approximate projective 2-designs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10476](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10476) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For every dimension I give a finite procedure producing the entire step function of the tolerance and piecewise algebraic optimal bases. A collision-free monomial orbit gives an accuracy-independent search cap. In dimension three the optimum drops from four to three at 1/3 and to two at the inverse square root of three. In dimension two the transition is at 1/2.

This is a terminating symbolic answer, potentially very costly. It counts shared rays once and handles endpoint inclusion by algebraic cells. The exact checks cover the finite identities in the proof, without attempting large-dimensional CAD.

## Sources and relation to previous results

No earlier submission found for PC-10476. The standard complete MUB construction and moment bounds are background. I use a uniform exact orbit cap, collision-pattern elimination and sharp low-dimensional spectra.

[MUB review](https://arxiv.org/abs/2410.23997), [cyclic measurements](https://arxiv.org/abs/2404.18847), [stronger Welch bounds](https://arxiv.org/abs/2602.13099).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Finite algebraic selectors for optimal basis designs and sharp qubit and qutrit thresholds. All dimensions and tolerances in the question, with comparison to algebraic endpoints for real parameters. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
