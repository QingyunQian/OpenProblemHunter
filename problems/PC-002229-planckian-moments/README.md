# Validity conditions for Reimann's Planckian relaxation-time formula in local quantum Hamiltonians

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2229) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Normalized nested commutators give a necessary and sufficient compact-window convergence criterion (equivalent to matching the Taylor coefficients of $F(u)$ at $u=0$) and a finite error certificate using a strip-to-disk expansion. In one dimension I obtain an explicit positive uniform error floor against exact $1/(1+u^2)$ agreement for fixed finite range, bounded scaled strength and controlled probe-to-signal ratio, quantifying the Cauchy Lagrange-interpolation cost of the known entire analyticity of 1D local dynamics (Araki 1969; Parker et al., arXiv:1812.08657, Sec. IV). Note that for $C = 2J\max(r,s) < 1$ an elementary any-dimension bound already excludes exact and approximate agreement (e.g., $\sup_{[0,1]}|F-L| \ge 11/30$ at $J=1/64, r=2, B=2$); the 1D floor adds new content only for $C \ge 1$, where exact rational checks give a positive floor of order $10^{-185.07}$ ($\sim 10^{-128}$ with Chebyshev nodes) at $C=1$ ($J=1/4$) and $\sim 10^{-1.84\times 10^6}$ at $\beta J = 1$. A separate one-sided diagnostic bounds the deviation caused by slow conserved or near-conserved modes.

The convergence criterion does not identify which physical properties of the initial state and observable yield Planckian relaxation; in the $C \ge 1$ regime where it applies nontrivially, the 1D floor rules out only exact equality and is far too small to decide practical approximate validity; and the slow-mechanism bound is a one-sided falsification test rather than a criterion confirming Planckian decay or separating it from transport bottlenecks in general.

## Sources and relation to previous results

No earlier solution was found for this card.

[Reimann](https://arxiv.org/abs/1603.00669) for the benchmark, [thermalization overview](https://arxiv.org/abs/1712.08790), [equilibration timescales](https://arxiv.org/abs/1902.05486), [Araki (1969)](https://link.springer.com/article/10.1007/BF01645134) and [Parker et al. (2019), Sec. IV](https://arxiv.org/abs/1812.08657) for entire complex-time locality in one dimension, and [one-dimensional complex-time locality](https://pmc.ncbi.nlm.nih.gov/articles/PMC10113381/) for further analyticity background. The word count is included in the proof.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A local moment test and a positive exact-agreement error floor for Planckian relaxation in chains. Partial result under the operational definitions in the question (does not determine physical state/observable properties yielding Planckian relaxation, practical approximate-validity thresholds, or a two-sided transport separation). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
