# PC-10754 · A quadratic heteroclinic tangency obstructs the stated unique path lifting property

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010754/) · **full solution**

No for the definition in PC-10754. In every dimension n ≥ 3 a degree-two automorphism has a heteroclinic point between distinct saddles and a short marked path such that every sufficiently close admissible path from that starting triple has at least two distinct continuous lifts over the whole interval.

For every degree d ≥ 2 an example in dimension n has at least d^⌊n/2⌋ lifts with distinct endpoints over every sufficiently close path from the same marked map. At the split endpoint all the indicated intersections are transverse. Continuation around loops there realizes every permutation of them.

The starting intersection is tangential, as permitted in the question. The distinction between existence and uniqueness is essential. The cited two-dimensional Theorem 1.5 asks for a continuous choice and is consistent with this example. No negative claim is made for the existence-only problem or for transverse starts. The supplementary construction counts the choices through arbitrary small perturbations in the full coefficient neighborhood. It uses an explicit finite set of loops to realize the permutations.

[Proof](proof.md) · [All degrees and permutations](branches.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Buzzard, Hruska and Ilyashenko, Kupka-Smale theorem for polynomial automorphisms of C² and persistence of heteroclinic intersections](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf#page=3), Theorem 1.5, for the existence formulation.
- [Ilyashenko, Some open problems in real and complex dynamical systems](https://doi.org/10.1088/0951-7715/21/7/t01), problem background cited by Physics Commons.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
