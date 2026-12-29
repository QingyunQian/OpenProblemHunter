# Dated research record for PC-90195

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Selected milestones and artifact history, 2026-12-29 UTC. Times are given to the minute and refer to the observed work or recording of a result. This is a partial record of the development and tests. No complete session transcript or formal verification is claimed.

## Starting point

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001) fixes the binary stabilizer convention. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) gave a polynomial recovery argument reaching $4/9-\epsilon$. In [the preceding submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13057), the lower bound for mixed logical operators still had exponent $1/2-\epsilon$. Applying the earlier estimates to pure logical operators had already given order $N^{2/3}$ in the second construction.

## Development

| UTC | Work and result |
|---|---|
| 04:10 | Checked Physics Commons records for the QEC selection. PC-90195 was still open. The previous balanced-axis construction and both earlier solution records were the starting comparison. |
| 04:37–04:40 | A strip elimination argument and a two-vertex rational test were recorded. The first bound concerned one strip. Splitting a pair supported on two strips leaves a common intersection syndrome. See [strip inverses](../strips.md). |
| 04:49 | Checked [Kalachev and Panteleev, Theorem 1](https://arxiv.org/pdf/2206.09973#page=7) for the local code choices, including the use of a dual on one of two independent factors. |
| 04:51 | Recorded the [thin-strip lemma](../thin.md). Its proof recovers a local coefficient at each good target, uses product expansion twice, and sums the weight lost to bad targets over geometrically contracting rounds. |
| 04:55–05:03 | The [trajectory estimate](../krylov.md) was developed from the empirical distribution of paired socket histories. The column-rank and finite-spectrum requirements were handled by the same count and by changing logarithmically many local coordinates. |
| 05:03–05:13 | An intermediate construction used a lifted third axis and achieved every fixed exponent below $2/3$. It localized the active third-coordinate set by growing a neighborhood for order $\log n$ steps. Its degree bound depended on the exponent loss. An alternative argument using only a small sum of weighted representation costs left a possible concentration at a few coordinates. |
| 05:16–05:18 | Introduced the [triangular circuit and local changes of basis](../circuit.md). The check Gram matrix becomes triangular after conjugation. A global polynomial annihilates the image, and a local observation identity uses the number of occupied coordinates. The architecture draws on [Spielman's recursive encoders](https://www.cs.yale.edu/homes/spielman/PAPERS/linearTimeIT.pdf#page=1). |
| 05:19–05:24 | The fixed projections removed the need to choose a new representative at every scale. Eigenvalue-one components can occupy many vertices while being invisible in the third kernel. The [main proof, §§3–6](../endpoint.md#3-a-local-polynomial-on-a-light-slice), accounts for them using cumulative filters. The cost of filtering is allowed to increase. Only the original control histories enter the closing entropy estimate. |
| 05:25–05:30 | Recorded the extension to low-entropy control classes, the circuit proof, and the complete assembly. Checked [the open problem record](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001), all issue states for the identifier, the [XYZ paper](https://arxiv.org/abs/2011.09746) and related public records. |
| 05:29–05:34 | Separate AI-assisted readings checked the local reconstruction, the circuit and the entropy inequalities. The text now spells out the extra zero state, the binary recurrence budget, and the selection of the profile classes before the random graphs. |
| 05:36–05:37 | A circuit diagnostic based only on singleton orbits failed its nonvacuity test. The paired check at the last gate supplies nonzero short orbits. The augmented diagnostic passed. |
| 05:40–05:48 | Ran all four finite diagnostics and repeated them on another remote CPU. The outputs agree. See the [work log](../log.md) and the four source files. |

## Scope

The result is specific to the constructed family of rectangular binary matrices. It makes no claim about decoding, typical distances for arbitrary XYZ products, or the invertible one-logical-qubit subclass. The [main proof](../endpoint.md) and its four supporting arguments contain all mathematical steps used for the claim.
