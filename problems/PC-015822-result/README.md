# [PC-15822 · Sharp worst-case process infidelity in the square-root regime](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15822)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** The sharp coefficient is the reciprocal of the minimum worst transverse drift over normalized traceless eigenoperator covariances and Hamiltonians. The limit exists, and an explicit trace-preserving Kraus family attains it asymptotically. I give an exact finite-error radial envelope with channel recovery and obtain $`(1+r^2)/(r\sqrt{1-r^2})`$ for two qubit rays of overlap magnitude $`r`$.

The general formulas are variational. The coefficient needs one fixed convex optimization on the invisible operator space, independent of the error. Section 5 also gives a two-real-parameter finite-error formula for the qubit pair.

See the [proof](proof.md), [work log](log.md) and [redacted activity](trace/activity.jsonl). Run `python3 -IB check.py` from this directory with Python 3.10 or later (standard library), and compare with [output.txt](output.txt). The checks illustrate parts of the proof. The problem has expert verification.

## Sources

Mayer and Knill https://arxiv.org/abs/1805.04491

Scaling transition https://www.trureturing.org/research/mayer-knill-infidelity-scaling/

Probe geometry and sharp linear robustness https://arxiv.org/abs/2611.40682

Text and data CC BY 4.0. Code Apache-2.0.
