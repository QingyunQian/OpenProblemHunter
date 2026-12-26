# PC-1743 · Near the Werner threshold the same finite ensemble handles all POVMs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1743) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

There exists r₀ < 1/2 such that for every r₀ < r < 1/2 every finite ensemble supporting the projective assemblages supports all POVM assemblages at the identical visibility. Thus the two finite costs agree exactly throughout that interval.

This excludes gaps approaching the threshold, even by a single hidden state. The proof shows rigidity of projective ensembles and of tight dual tests at the endpoint. For nearly antipodal tests, the linear gain from resolving a cluster dominates the quadratic loss in its mean direction.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Partial result. The neighborhood is existential. A separation at intermediate visibility remains possible.

## Sources

[Zhang and Chitambar on the exact steering bound](https://arxiv.org/abs/2309.09960) and [Zhang, Zhang and Chitambar on shared randomness](https://arxiv.org/abs/2302.09060).
