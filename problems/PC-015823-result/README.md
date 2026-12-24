# [PC-15823 · Exact process fidelity with unequal ETF tolerances](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15823)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** I give an exact structural solution via a unique positive root branch in $`d^2+N`$ real variables with channel reconstruction at its endpoint, including zero tolerances. For positive tolerances and positive optimum all optimizers lie in one transformed active frame span. For the qubit simplex I derive a triangle criterion and a zero-tolerance formula giving $`7/16`$ at $`(0,3/16,3/4)`$ versus $`3/8`$ at the same mean with equal tolerances.

The general solution is algebraic and may be expensive. It uses a log-determinant path, Schur complements and an ETF-specific restriction on the optimal support. The simplex examples include explicit optimal Kraus lists and an independent numerical dual check.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Mayer and Knill, symmetric probes and fidelity bounds https://arxiv.org/abs/1805.04491

Tarski–Seidenberg projection theorem https://en.wikipedia.org/wiki/Tarski%E2%80%93Seidenberg_theorem

Text and data CC BY 4.0. Code Apache-2.0.
