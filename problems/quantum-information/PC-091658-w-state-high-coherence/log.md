# Research log for PC-91658

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The pure-state and large-floor results serve as comparison points. A weighted identity treats small perturbations and the terminal zero leaves absorb the Taylor remainder. A second argument uses equality at return and a continuation outside the return cone to handle policies with moment exponents approaching zero.

## Verification

The directional tree is compact after ordering the two children. Slopes at indices two apart are separated on the finite tree. Expanding the two child squares gives exactly the nonnegative difference in (4). Connectivity to a terminal reference zero controls positive terminal deviations. I checked the small-radius parity cases of the return induction and the domain of the concave continuation at first exit. The Laplace comparison and large-exponent estimate are inputs from Titov, sections 2 and 3.

## Scope

The interval is existential. This does not prove the comparison at all intermediate coherences or give a size-independent width.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091658/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485)

[1] S. Bugu, [Quantum learning of multiqubit coherence with adaptive local measurements](https://arxiv.org/abs/2612.37583), for the problem setting and asymptotic comparison.

[2] D. Titov, [Fixed-X optimality at the pure endpoint and eventual exactness at fixed noise](https://github.com/DTitovAI/physics-commons-research/blob/9946fd50d273aae4838936c5e1e5c56f65f70310/pc-91658/proof.md), §§1–3 for the kernel and the pure-state inequalities used here, §4 for the previous mixed regime.

[3] [Problem proposal #16485](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485), including the endpoint convention.

## Prior work on this problem

Bugu [1] gives equality of the large-size limits. [Titov, #16775](https://github.com/OpenRSI-Foundation/physics-commons/issues/16775) proves the comparison at the pure endpoint and under a large-floor condition, hence for all sufficiently large even sizes at fixed coherence. I use his pure-state comparisons and kernel. His mixed-state criterion does not reach arbitrarily small positive floors at fixed size.
