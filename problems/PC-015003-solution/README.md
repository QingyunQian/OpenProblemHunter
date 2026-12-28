# PC-15003 · Connectedness of the bifurcation-measure support in every degree via weighted escape-rate tori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015003/) · **full solution**

Yes for every d ≥ 3, in the full marked space including the root parameter a. Lift tori of distinct critical heights to a connected critical-value cover. The trace of a weighted maximum current controls their radial energy. A separation of the limiting support would then induce a binary function invariant under an irrational angle flow on each torus component. Comparing boundary traces across height chambers makes this label constant on the whole cover.

Connectedness persists on connected normal finite algebraic covers unramified where a is nonzero and the marks are distinct. Every neighborhood of the support contains a loop on which a winds once about zero. On compact subsets of the cone the lifted laws converge with quadratic Wasserstein error o(√t) at log radii tv, uniformly even for ties. Almost every separated angle has one common limit for all the nontangential approaches in (A) of covers.md.

The proof uses neither connectedness of an individual lifted torus nor continuity of the landing map. The two distinct uses of Bedford–Taylor products, the small-increment estimate and the comparison of sheets are given explicitly. The neighborhood statement does not assert the existence of a loop in the support itself. The cover argument uses continuity of the products on an integration current, including over possible branch points.

[Proof](proof.md) · [Finite covers and angular limits](covers.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin, Bifurcation currents and equidistribution on parameter space](https://arxiv.org/abs/1111.3989), Question 3.14 in the arXiv text.
- [Dujardin and Favre, Distribution of rational maps with a preperiodic critical point](https://arxiv.org/abs/math/0601612), in particular Section 6 on polynomials, escape rates and Böttcher coordinates.
- [Gauthier, arXiv:1312.7554](https://arxiv.org/abs/1312.7554), Section 1 for background on the support and critical currents.
- [Milne, Lectures on Étale Cohomology, Theorem 3.4 in these notes](https://www.math.mcgill.ca/goren/SeminarOnCohomology/Milne.pdf#page=28), the Riemann existence theorem.
- [Demailly, L² vanishing theorems for positive line bundles and adjunction theory](https://www-fourier.univ-grenoble-alpes.fr/~demailly/manuscripts/cime1994.pdf#page=14), for the product with a positive closed current.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
