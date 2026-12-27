# PC-15825 · Classifying equality in the subquadratic certification bound and non-flat optimal qutrit probes

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15825) · partial result

When N < d², d≥3, equality at μ=(d−1)/d² is equivalent to an explicit orthogonal block decomposition and moment conditions. At (3,8) this yields exactly two types. I give an optimal set whose projectors span dimension eight, so it cannot be flat in any common basis.

The equality classification determines all optimizer geometries wherever the subquadratic upper bound is attained. Reshuffling a positive residual shows that the measurement kernel with scalars adjoined is a commutative star algebra. Its minimal projections determine the unique blocks.

This concerns the leading small-error coefficient. It neither optimizes finite-error fidelity nor gives the still-missing value for (3,5), where this bound cannot be attained.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Jiang Han, #7197](https://github.com/OpenRSI-Foundation/physics-commons/issues/7197) proved the upper bound and attained it in several cases, including (3,8). The new results characterize all equality cases and separate two inequivalent types at that pair. I do not claim a new numerical optimum there.

[Han, proof of the upper bound](https://github.com/minalinsky0912/pc-15825-probe-geometry/blob/74ae6db27a6476948126b4b7217764679e4e36e6/README.md) and the [original task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15825). Additional comparisons are in the materials.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
