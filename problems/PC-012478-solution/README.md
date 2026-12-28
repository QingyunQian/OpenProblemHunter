# PC-12478 · A smooth mixing horseshoe whose invariant dimension supremum is not attained ergodically

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012478/) · **full solution**

No. A smooth, locally maximal mixing horseshoe in dimension five has Hausdorff dimension 2 and invariant-measure dimension supremum 2. All its ergodic measures have dimension strictly below 2. One fixed diffeomorphism carries ergodic measures of dimension at least 2 − 1/j for every integer j ≥ 2.

The supplement gives a volume-preserving smooth counterexample in dimension three, the smallest possible ambient dimension. A mixing horseshoe with constant diagonal derivative has Hausdorff dimension one. Ergodic measures of dimension exactly 1−1/j converge weakly to its measure of maximal entropy, whose dimension can be made arbitrarily small. Every ergodic invariant measure has dimension strictly below one.

Two symbolic streams have distinct stable contraction rates. A smooth coefficient suppresses older digits for the uniform symbolic law, yet supplies a separate adjustable constant on each of countably many high-entropy subsystems. The proof uses cylinder counting and an averaged energy estimate, with a simultaneous choice of all parameters. A nonergodic mixture actually attains 2.

The three-dimensional construction in conservative.md is independent. It uses a single symbolic stream, a countable partition of small entropy and a divergence-free extension of the local branches. The approximating ergodic measures and the limit live on the same set once the map is fixed.

[Five-dimensional construction](proof.md) · [Three-dimensional conservative construction](conservative.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Cao and Zhao, Dimension theory in non-conformal smooth systems](https://www.sciengine.com/doi/10.1360/SSM-2024-0344), problem context.
- [Chen, Luo and Zhao, Measures of maximal and full dimension for smooth maps](https://doi.org/10.1017/etds.2023.12), the average-conformal case.
- [Hou and Tian, Analytic Paths of Ergodic Measures with Prescribed Invariants](https://arxiv.org/abs/2606.22861), related setting. The counterexample proof uses only elementary dimension estimates and the ergodic theorem.
- [Barreira and Wolf, Measures of maximal dimension for hyperbolic diffeomorphisms](https://doi.org/10.1007/s00220-003-0858-9), [Corollary 3, surface case](https://citeseerx.ist.psu.edu/document?doi=aa7bd74c346be3fe55887ecc83bf5a2842b82e69&repid=rep1&type=pdf#page=3).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
