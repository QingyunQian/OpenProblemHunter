# PC-13459 · A woven counterexample with quadratic mass loss and two Lipschitz test potentials

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013459/) · **full solution**

The proposed higher-dimensional implication fails. I construct a strongly approximable woven current with complex two-dimensional plaques and a product of two positive closed (1,1) currents with Lipschitz potentials. Every subordinate local web accounts for at most a fixed fraction strictly below one of the mixed product. The example also embeds in complex codimension two.

More generally, for any plaque dimension p, number of factors 2 ≤ q ≤ p and positive codimension, the construction gives loss O(r^q) and an attained optimal fraction strictly between zero and one. For locally Lipschitz potentials, o(r^q) suffices on nested grids with the stated interior frequency property. At O(r^q) any residual trace there is concentrated where every potential fails to be differentiable.

This uses the woven case of geometric currents. It does not assert failure for a class requiring pairwise compatible plaques. The construction works with translated grids. The obstruction holds for all local subordinate web representations, including ones unrelated to the web used to get the O(r²) bound. The positive estimate in threshold.md applies to grids whose faces are null for the product trace and whose central subcubes are visited with uniformly positive lower frequency almost everywhere for this trace. Almost every translation of a fixed dyadic grid satisfies those conditions.

[Proof](proof.md) · [Sharp exponent in all dimensions](threshold.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin, Geometric methods in holomorphic dynamics, §§1.1–1.3, Question 1.3](https://arxiv.org/pdf/2109.04185).
- [Oberwolfach report on local characterization of zonoids, pp. 42–43 of the PDF](https://publications.mfo.de/bitstream/handle/mfo/2986/OWR_2006_56.pdf?isAllowed=y&sequence=1#page=43) for Weil's convex-geometric precedent. The proof includes the required construction.
- [Handbook of zonoid calculus, §1.2](https://iris.sissa.it/retrieve/ef5d249b-5948-4b72-b3fa-eef9f375f9ec/The_Handbook_of_zonoid_calculus%20bw.pdf#page=34) for terminology.
- [D. Ryabogin and A. Zvavitch, Analytic Methods in Convex Geometry, Sections 5–6](https://www.math.kent.edu/~zvavitch/lectPoland_4_6_2014.pdf#page=37), on cosine transforms and local characterization.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
