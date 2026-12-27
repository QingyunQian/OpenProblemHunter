# PC-2864 · An affine perturbation disk and open bifurcation sets in every ordinary degree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002864/) · **full solution**

Yes. For each ordinary degree d ≥ 2 there is a nonempty relatively open set of plane polynomial automorphisms entirely in the weak bifurcation locus. Such sets can be found arbitrarily near a common quadratic configuration in the coefficients of degree at most d.

The issue here is the entire relative coefficient space for fixed ordinary degree, which can involve different factorization types. I prove that the quadratic construction admits a disk of tests through arbitrary nearby automorphisms by affine precomposition, and keep the dynamical degree constant by a homogeneous cone condition. The argument does not require any factorization stratum to be open.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [Q] Q. Qian, [Interior approximation in the full dissipative coefficient family](https://github.com/QingyunQian/OpenProblemHunter/blob/2413754f19e0ca23cdf8e3f90877ee1d61fff6c4/problems/PC-013465-solution/proof.md), Sections 1–9. The extra input is the finite branch construction with its common parameter circle.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of the plane](https://arxiv.org/abs/1305.2898), Theorem A′ and Corollary 3.6.
* [D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollaries A.2 and A.3.
* [Zhang’s announcement of joint work with Avila and Lyubich](https://dynamist.pages.ist.ac.at/newhouse-phenomenon-in-the-complex-henon-family/), for context on quadratic unfoldings.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
