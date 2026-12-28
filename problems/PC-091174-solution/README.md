# PC-91174 · Sharp edgewise Stokes drag and an attaining plate from finite spline matrices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091174/) · **full solution**

I give a limit characterization of the sharp minimum and an attaining convex plate. At mesh h, a finite list of positive definite matrices gives a number r with (r−h)/(1+400h) ≤ D_* ≤ (r+h)/(1−240h). The associated polygon lists converge as compact families to the full set of centered minimizers. Equations (5)–(6) specify one attaining outline deterministically from finite lists by ordered limits. The key estimate is an energy contraction for local discretization of signed vector tractions, valid even for nonsmooth convex competitors.

The added finite certificates give 10.03603 < D_* < 10.392745. For the lower bound I use two scalar combinations of the planar velocity trace with anisotropic rearrangement, coupled by an exact matrix inequality for every frequency direction. For the upper bound a specified strictly convex support passes six vector moment tests on signed tractions.

This uses the requested characterization option. The value has an explicit stopping rule. The tie-resolved support function is an exact limit formula, with no assertion of a computable tie-breaking rate or uniqueness. No continuum shape minimization remains in the formulas. The finite lists can be extremely large. The accompanying tests check the individual matrix evaluations and the disk normalization, without attempting the global enumeration. The bounds in bounds.md are finite comparisons separate from the exact limit formula. Both have been checked in two rational representations. The explicit trial plate is only an upper-bound witness.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

[Finite bounds](bounds.md) · [Polynomial certificates](bounds.py) · [Laurent cross-check](laurent.py) · [Arb matrix checks](plate.py) · [Independent quadrature](check_direct.py) · [Outputs](checks.txt)

## Sources

- [Zhang and Cui, Which flat plate has the least edgewise Stokes drag?](https://github.com/DelicateNorman/edgewise-stokes-plates/blob/3ad4479aa9d69cbdf2722df4ea08124925962465/proof.md), especially Sections 2–5, 13 and 15.
- [Hinton and Dalwadi, Drag-minimising bodies in confined Stokes flows](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/dragminimising-bodies-in-confined-stokes-flows/BD0C9FAC32C724C5123D904192565DAB), related shape problem with different geometry. The spline comparison is proved directly here.
- [Denis Titov, Section 5 of the solution to PC-91174](https://github.com/DTitovAI/physics-commons-research/blob/c3933bb2dfee276358bc442380f822d8071e756d/pc-91174/proof.md), for the vector second-moment comparison extended in the new upper certificate.
- [Almut Burchard, A Short Course on Rearrangement Inequalities, Theorem 4.1](https://www.math.utoronto.ca/almut/rearrange.pdf), for three-function rearrangement.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
