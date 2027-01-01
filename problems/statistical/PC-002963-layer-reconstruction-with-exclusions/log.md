# Research log for PC-2963

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

After comparing with the prior slab construction in #10447, I checked the use of successive mirrors for short histories, the examples of legal row expansions, and continuity of the singular criterion at fixed rank. Only the first question is advanced here.

## Verification

I checked the lower-triangular change of basis and the transverse collar at its boundary. The safe patch must be possible under every exterior. At the second step the reflected slab of width two is what removes the unknown negative layer. In the singular case the conditional projection uses squared vertical weights so that the extra forward neighbor contributes a visible ratio. The contraction uses a supremum over all finite products.

## Scope

No claim of priority on the second question, and no claim of generality beyond the criteria proved. The positive singular result allows an arbitrarily strong interaction between groups, with a neighborhood depending on the interaction, activities and dimension. The capacity example requires the stated minor condition.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002963/)

[1] Peled and Spinka, [Long-range order in discrete spin systems](https://arxiv.org/abs/2010.03177), especially §11.4.

[2] Kuang, [Physics Commons #9030](https://github.com/OpenRSI-Foundation/physics-commons/issues/9030).

[3] Damböck, [Physics Commons #10447](https://github.com/OpenRSI-Foundation/physics-commons/issues/10447).

[4] Damböck, [Translation symmetry via the law of a layer](https://github.com/JD-AI-Research-Labs/physics-commons-pc2963/blob/a8bb340444c2bbc6f7d8b50fd931bf239ce9be9e/layers.md), §§1–4.

## Prior work on this problem

Peled and Spinka [1] pose the questions and classify states under high-dimensional hypotheses. Kuang [2] treats the line and a class of Ising lifts. Damböck [3,4] refuted the second assertion and proved the first for strictly positive invertible matrices. I use his mirrored slab theorem and reduction to coordinate layer reconstruction. The new arguments treat forbidden pairs using a cleared patch, a transverse collar and a second mirror, and singular interactions using a conditional one-site projection.
