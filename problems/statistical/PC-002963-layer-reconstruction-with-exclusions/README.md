# PC-2963 · Parity symmetry with forbidden spin pairs and singular interactions by reconstructing layer laws

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sublattice translation invariance and finiteness of ergodic maximal-pressure Gibbs states on Z^d](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/)

**Partial result**

I prove parity symmetry by recovering cylinder moments from legal Gibbs ratios in a collar around each test set. An order condition covers simultaneous exclusions on hereditary sets, two-species Widom–Rowlinson, and weighted capacity constraints with nonzero leading minors. A second criterion uses weighted projections and contraction on local basis coefficients. It covers positive singular interactions near any cloned invertible positive interaction at fixed rank, even when all rows become nonproportional.

No claim of priority on the second question, and no claim of generality beyond the criteria proved. The positive singular result allows an arbitrarily strong interaction between groups, with a neighborhood depending on the interaction, activities and dimension. The capacity example requires the stated minor condition.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/)

[1] Peled and Spinka, [Long-range order in discrete spin systems](https://arxiv.org/abs/2010.03177), especially §11.4.

[2] Kuang, [Physics Commons #9030](https://github.com/OpenRSI-Foundation/physics-commons/issues/9030).

[3] Damböck, [Physics Commons #10447](https://github.com/OpenRSI-Foundation/physics-commons/issues/10447).

[4] Damböck, [Translation symmetry via the law of a layer](https://github.com/JD-AI-Research-Labs/physics-commons-pc2963/blob/a8bb340444c2bbc6f7d8b50fd931bf239ce9be9e/layers.md), §§1–4.

## Prior work on this problem

Peled and Spinka [1] pose the questions and classify states under high-dimensional hypotheses. Kuang [2] treats the line and a class of Ising lifts. Damböck [3,4] refuted the second assertion and proved the first for strictly positive invertible matrices. I use his mirrored slab theorem and reduction to coordinate layer reconstruction. The new arguments treat forbidden pairs using a cleared patch, a transverse collar and a second mirror, and singular interactions using a conditional one-site projection.
