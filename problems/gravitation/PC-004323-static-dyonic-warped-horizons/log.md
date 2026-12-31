# Research log for PC-4323

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the Hodge projection in the 2009 argument with projection of a variable multiplier. This led to checking the static system before imposing constancy. I verified the magnetic orientation, the explicit example, the two axis normalizations and the orbit equations. For the converse I checked the separate quadratic-warp and potential formulas in the symmetry reduction paper. All claims concern the near-horizon equations.

## Verification

In the example T=6, B=0 the minors are −9/2, 0, −15/2 in the order of (3). The two axes are independent since the endpoint determinant is eT. The metric determinant follows from det E=−eF and the determinant of the diagonal quadratic form in (4). The trace in (7) equals −2(1+F), and the first diagonal residual (8) vanishes identically. Smoothness kills the radial integration constant. Existence needs no classification theorem.

## Scope

The explicit solutions are verified directly with the field equations, independently of the hidden symmetry result. Exhaustiveness uses the quadratic and rational forms in arXiv:1104.2260. No embedding into a global asymptotically flat black hole is asserted.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004323/)

Kunduri and Lucietti, [Static near-horizon geometries in five dimensions](https://arxiv.org/pdf/0907.0410), §3, Eqs. (19)–(22), and the projection issue in Lemma 1. Kunduri and Lucietti, [Constructing near-horizon geometries in supergravities with hidden symmetry](https://arxiv.org/pdf/1104.2260), Eqs. (3.17), (4.18), (4.24), for the functional form in the two-rotation sector. See also [Existence and uniqueness of near-horizon geometries for 5-dimensional black holes](https://arxiv.org/abs/1812.08285) for the harmonic-map setting.
