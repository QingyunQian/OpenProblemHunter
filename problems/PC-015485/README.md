# PC-15485 · Coherent branch-and-bound with ambiguous estimates and an explicit enlarged-tree bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15485) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I give a composition theorem with square-root dependence on the size bound for the relaxation tree expanded by 2ε, exact optimum recovery on a known value grid and logarithmic failure overhead. No gap is assumed between intermediate relaxation bounds and pruning thresholds.

A failed estimate receives its own dummy leaf. Solver outputs can remain in superposition along the path. A zero-phase witness handles positive decisions even above the optimum, while a telescoping identity controls negative decisions. A mixed-integer linear example shows exponential pruning inflation.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Full composition theorem under explicit hypotheses, including fixed branching, a supplied bound on the enlarged tree, reversible access and exact leaf recovery. Speedup depends on that bound and the actual solver costs.

## Sources

[Optimization survey](https://arxiv.org/abs/2312.02279), [backtracking walk](https://arxiv.org/abs/1509.02374), [electric networks](https://arxiv.org/abs/1302.3143), [tree-search algorithms](https://arxiv.org/abs/2210.03210).
