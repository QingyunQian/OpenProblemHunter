# [PC-15823 · Exact process fidelity with unequal ETF tolerances](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15823)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Section 1 characterizes the minimum as the endpoint of the generic SDP log-determinant barrier (central) path in $`d^2+N`$ real variables with channel reconstruction at its endpoint, including zero tolerances; this exists for any SDP and does not yield an analytic closed-form formula or explicit dependence on the tolerance vector for the general $`(d+1)`$-ray simplex (which remains open). For positive tolerances and positive optimum all optimizers lie in one transformed active frame span. Explicit analytic results and optimal Kraus lists are proved for the qubit trine ($`d=2, N=3`$), including a triangle criterion and a zero-tolerance formula giving $`7/16`$ at $`(0,3/16,3/4)`$ versus $`3/8`$ at the same mean with equal tolerances.

The general central-path characterization is algebraic, generic to semidefinite programs, and may be expensive; explicit closed-form formulas are established only for the qubit trine ($`d=2, N=3`$). The simplex examples include explicit optimal Kraus lists and an independent numerical dual check.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Mayer and Knill, symmetric probes and fidelity bounds https://arxiv.org/abs/1805.04491

Tarski–Seidenberg projection theorem https://en.wikipedia.org/wiki/Tarski%E2%80%93Seidenberg_theorem

Text and data CC BY 4.0. Code Apache-2.0.
