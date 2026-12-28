# PC-13460 · Vanishing self-intersection for diffuse uniformly laminar currents by a transverse mass cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013460/) · **full solution**

No. On any compact complex surface the cohomological square of such a current vanishes. In CP² the square of a nonzero positive closed (1,1) class is strictly positive. The proof allows general holomorphic motions and imposes no transverse energy condition.

For a measured lamination by complex hypersurfaces on any compact complex manifold the class is nef and has zero cup product with every closed directed positive current. Smooth representatives with negativity O(t) have tangential norm O(t log²(1/t)) uniformly on the lamination. The construction also gives a zero pairing with directed positive ddᶜ-closed currents of bidimension (1,1).

The cutoff height is chosen separately at each point to discard a fixed mass. Its leafwise Laplacian becomes a variance controlled by a ratio of three moving points. On overlaps, matching the discarded mass gives uniform agreement after the smooth correction, even where both untrimmed potentials are infinite. Only the cohomological square is used. The ambient proof uses a squared-distance cutoff and controls the Hessian introduced by a smooth maximum on chart overlaps. Both proofs require nonsingular flow boxes along the support.

[Proof](proof.md) · [Smooth representatives in all dimensions](forms.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin, Geometric methods in holomorphic dynamics](https://arxiv.org/pdf/2109.04185#page=7), Question 1.4 and the uniform lamination setting.
- [Kaufmann, Self-intersection of foliated cycles on complex manifolds](https://arxiv.org/abs/1602.07238), Theorem 1.1 and Corollary 5.3, for the transversally Lipschitz setting.
- [Alkateeb and Rebelo, Examples of Harmonic Foliated Currents and Singular Levi-flats on the Projective Plane](https://arxiv.org/abs/2304.03744), for comparison with the singular setting.
- [Demailly, Complex Analytic and Differential Geometry](https://www.ime.usp.br/~cordaro/wp-content/uploads/2022/03/Jean-Pierre-Demailly-Complex-Analytic-and-Differential-Geometry-1.pdf), Chapter I, Section 5E, for the regularized maximum.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
