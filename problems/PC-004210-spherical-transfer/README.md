# Validity of toroidal-mode cascade models for large-amplitude spherically polarized MHD turbulence

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4210](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4210) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I isolate the poloidal contribution to stationary transfer as net resolved poloidal input minus dissipation, plus a bounded cross term $R$ with $|R|\le B$. Using $\nabla\cdot p^\mp = 0$, integration by parts moves the derivative in $F(p^\mp,t^\pm,t^\pm)$ onto the low-pass filtered field $Pt^\pm$ so that every gradient in $B$ acts solely on $Pt^\pm$ and $B$ depends only on undifferentiated $L^3$ norms of the unfiltered fields (remaining finite as $\mathrm{Re}\to\infty$, verified by a $k_{\rm hi}\in\{10,100,1000\}$ UV-invariance check). This yields two-sided discrepancy bounds that allow large parallel increments. For strictly perpendicular spatial dependence the cross term vanishes exactly.

The original small-amplitude estimate alone is inadequate here. The new bound separates perpendicular advection from parallel gradients and includes the resolved power balance. I also correct the covariance identity by symmetrizing the two transported slots. Nine stationary Galerkin checks verify the budget. These are manufactured checks and do not establish which stationary turbulent ensembles realize the hypotheses.

## Sources and relation to previous results

No matching solution issue found. I give an efficiency-dependent sufficiency test and an explicit transfer counterexample beyond the known polarization kinematics.

[Critical balance](https://arxiv.org/abs/2006.04677), [spherical nonlinear interactions](https://arxiv.org/abs/2110.11454), [constant-strength constructions](https://arxiv.org/abs/2206.07447).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
