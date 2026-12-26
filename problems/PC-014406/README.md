# PC-14406 · A bulk gap obstruction for the crystal to Pfaffian ramp without a site cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14406) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For bounded-length local paths with positive on-site repulsion, a locally distinguishable crystal band cannot reach a Pfaffian code band of linear correctability radius with a uniform gap. At fixed filling the minimum band gap falls below L^(-a) for every 0<a<1/4. For the uniform zero-hopping-in-one-direction start a row twist gives a separate O(1/L) upper bound.

Quantitative obstruction in the extended-system branch. A fixed-number occupation bound justifies a polylogarithmic local cutoff along the path, before applying spectral flow.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Requires genuine order at the initial endpoint and the stated topological property at the final endpoint. This does not cover a changing graph or prove that the small-cylinder CDW contrast survives widening. The finite ramp question remains open.

## Sources

[Palm et al., thin cylinders and preparation proposal](https://arxiv.org/abs/2011.02477), [Bravyi, Hastings and Verstraete, locality and topological order](https://doi.org/10.1103/PhysRevLett.97.050401), [Bachmann et al., spectral flow](https://arxiv.org/abs/1102.0842), [bosonic area laws and truncation](https://www.nature.com/articles/s41467-026-72404-w).
