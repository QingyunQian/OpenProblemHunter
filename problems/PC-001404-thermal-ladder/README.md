# A local spin mediator with transmitted errors and a logarithmic recovery window (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1404](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1404) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** Defines a local spin-mediator coupling on horizontal edges of a square toric code and derives the exact lifted ferromagnetic ladder dynamics in the Davies secular limit, proving a $(\log L)/4$ recovery lower bound.

**Explicit scope limits.** (1) The $(\log L)/4$ recovery bound uses **only** the probability $e^{-t}$ that a code spin has not yet been updated; the exact same $(\log L)/4$ window holds at infinite temperature ($\beta = 0$) and with the mediator decoupled ($J = g = 0$). Therefore this lower bound does **not** capture the influence of transmitted mediator fluctuations or temperature (a temperature- or coupling-dependent storage-time bound or matching upper bound remains open), although the separate monotone-coupling argument proves finite-time code flip intensities depend on mediator history. (2) Allowing $X$ and $Z$ errors only on horizontal edges decomposes the toric code into **independent one-dimensional ring repetition codes**, so genuine two-dimensional anyon dynamics is absent.

## Sources and relation to previous results

No earlier submission found on PC-1404. Uses the standard Davies weak-coupling limit and graphical monotonicity / coupling methods on 1D Ising ladders.

[Self-correcting memory review](https://arxiv.org/abs/1411.6643), [coupled-bath background](https://arxiv.org/abs/2306.03892).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result and explicitly disclosed that the $(\log L)/4$ bound uses only $e^{-t}$ (independent of $\beta, J, g$) and that horizontal-edge errors reduce the code to independent 1D ring repetition codes.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
