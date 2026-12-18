# Finite algebraic root selectors and obstructions for universal projective simulation thresholds

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3662) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

This is a **partial result**: I prove finite CAD root-selection formulas showing that $c_d$ and $q_d$ are algebraic numbers over $\mathbb{Q}$ in every dimension $d\ge 3$, an exact $d^2+1$-branch auxiliary-qubit simulation test, attainment of $c_d$, and explicit upper bounds $q_d < 1$ with evaluated frame singular values $\sigma$ (analytically $\sigma \ge [(2d-1+(d-1)\sqrt{2})\sqrt{2d}]^{-1}$ for all $d \ge 3$, and exact $\sigma_{\mathrm{SIC}} = 1/(2\sqrt{3}) \implies q_3 \le 5/6$ via the Hesse SIC in $d=3$). Computing exact numerical values of $c_d$ or $q_d$, improving the known dimension-independent lower bounds ($c_d \ge 0.02$, $q_d \ge 1/8$), and exhibiting an explicit tight POVM for any $d \ge 3$ remain open. No tractable CAD evaluation or closed elementary formula is claimed.

## Sources and relation to previous results

No earlier submission found for PC-3662. In relation to [Kotowski & Oszmaniec (`arXiv:2501.09339`)](https://arxiv.org/abs/2501.09339), which proves the dimension-independent lower bounds $c_d \ge 0.02$ and $q_d \ge 1/8$, our elementary ray-sampling $1/d$ lower bounds are strictly weaker for $d > 50$ and $d > 8$ respectively. The new contributions here are the exact polynomial-system / CAD characterization (including auxiliary-qubit failure rank $|\operatorname{supp} b^\ell|+\operatorname{rank} F_\ell \le 2d$ with $d^2+1$ branches), visibility attainment, and explicit evaluated $q_d < 1$ upper bounds for all $d \ge 3$.

[Pretty-good simulation](https://arxiv.org/abs/2501.09339), [nonprojectivity and SICs](https://arxiv.org/abs/2508.03652), [certification](https://arxiv.org/abs/2511.04446), [qubit implementation](https://www.nature.com/articles/s41534-022-00589-1).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Finite algebraic root formulas for universal visibility and one-qubit success thresholds. Both universal thresholds and tight-input selection as finite functions of integer dimension. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
