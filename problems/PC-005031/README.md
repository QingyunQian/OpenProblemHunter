# PC-5031 · Exact first crossing and a multicolumn criterion for nonlinear QWZ strips

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5031) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

At either zero-sine momentum with cosine c, a finite strip first crosses zero at κw=−u−tc when this gives positive norm, with t the hopping. Resolving the opposite boundary kernel proves actual fixed-norm continuation. There is also an explicit two-column family at dimensionless norm 10/3 at every width at least two.

I classify the zero candidates by scalar recursions and give a necessary and sufficient semialgebraic test for actual crossings and continuation, including mixed and singular roots. The proof compares bulk and local thresholds and applies to Wilson hopping 1/h.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Exact finite-width crossings are distinguished from exponentially small splitting. Persistence refers to existence at all finite widths. The general decision procedure may be expensive. No dynamical stability assertion.

## Sources

[Nonlinear QWZ paper and supplement](https://arxiv.org/pdf/2307.16827), especially (S48) and Fig. S6, for the already known one-column zero mechanism. The continuation test uses standard real algebraic geometry, including [Hardt triviality](https://doi.org/10.2307/1971100).
