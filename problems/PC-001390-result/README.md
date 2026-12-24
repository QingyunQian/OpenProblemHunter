# PC-1390 · Delayed innovations and a convergent slew-limited bound on extracted work

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-time work bounds for continuously monitored quantum systems with delayed feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390)

**Full solution**. Tight finite-duration expected work for delayed diffusive feedback with amplitude and slope constraints.

The information term is the entropy Hessian at the predictor applied to the old innovation propagated through the actual delay line. A Bellman recursion gives attainable lower values and an explicit upper allowance vanishing linearly in mesh size.

Standard finite-dimensional bounded-operator diffusive SME at positive temperature. Assume Lipschitz dependence of drift on control for the explicit rate and a frozen Gibbs-preserving bath for the nonnegative entropy-production interpretation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
