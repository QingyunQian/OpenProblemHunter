# PC-15663 · The closed-period kernel via continuous scalar coboundaries and two upper triangular derivatives

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015663/) · **full solution**

I characterize zero periods by approximation of F itself by scalar coboundaries of one fixed upper triangular walk on the original frame space. For every probability, radius and positive tolerance there is a continuous scalar transfer solving the equation exactly on the whole prescribed orbit balls about a compact set of centers of mass above one minus the tolerance. Equivalently, a single sequence works in the uniform statistical sense (S) of single-frame.md. These are also characterizations by sums of the geodesic and horocycle derivatives of continuous coefficients. Apply them to the difference for equal period data.

The transfers are continuous across leaves. The quantifiers in (L) and (S) matter. No one everywhere exact scalar transfer or ordinary uniform limit is asserted. The proof uses the framed Plateau problem, compact-surface effective horocycle equidistribution for Hölder data, and a construction on noncompact leaves.

The earlier test (2) in proof.md reads the zero-period condition as a large-n limit with a uniform rate. On a compact leaf of area V, T_n F tends to V^(-4) times the integral of F. On noncompact leaves it tends to zero. The error for bounded F is O(||F||_infinity n^(-3/2)). That estimate uses the k-surface geometry essentially only for a uniform injectivity radius and needs no Hölder regularity. It applies to general PSL(2,R) laminations with this property. The bounded four-frame transfer is a separate conclusion.

[Main theorem and proof](single-frame.md) · [Supplementary return estimate](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Alvarez, Lowe and Smith, Question 1.10 and §§2.1–2.3](https://doi.org/10.5802/jep.309) for the question, framed action and periods.
- [Survey, §5.3](https://arxiv.org/abs/2502.07626) and [related work](https://arxiv.org/abs/2609.29470) for context.
- [Ravotti, Theorem 2](https://arxiv.org/pdf/2107.02090) for the compact-quotient horocycle estimate.
- [Lusin–Novikov as stated in Theorem 2.2](https://math.berkeley.edu/~weilacher/Borel_LLL_for_finite_asi.pdf) for projections with countable sections.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
