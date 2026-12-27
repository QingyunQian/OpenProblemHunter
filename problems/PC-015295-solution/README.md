# PC-15295 · A polynomial recognition test for TQFT contractions by third multiplicative differences

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015295/) · **full solution**

For both Bridges–Samperton families the three conditions hold exactly for abelian pointed fusion with every local scalar table in its given gauge quadratic on the independent object labels. Test constancy of all second multiplicative differences. The largest table has three independent labels, yielding O(|A|^9) bounded-size algebraic comparisons after the fusion test and polynomial bit complexity.

The necessity proof uses a swap of two rows in a product with shared last variable. It cancels the weight of the fusion graph without any additional pinning constraints. Sufficiency treats arbitrary partial sums, including cancellations, and verifies all three conditions. This addresses arbitrary tensor networks, complementing the closed-manifold classification.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Bridges and Samperton, Towards a Complexity-Theoretic Dichotomy for TQFT Invariants](https://arxiv.org/pdf/2503.02945), Section 2, full version with the modular tensors. [TQC version](https://doi.org/10.4230/LIPIcs.TQC.2025.5).
- [Cai and Chen, Complexity of Counting CSP with Complex Weights](https://arxiv.org/abs/1111.2384), fixed-language dichotomy.
- [Liu and Meng, From Block Orthogonality to Decidability in Complex-Weighted Counting CSP](https://arxiv.org/abs/2608.14845v2), Section 2, definitions of generated functions and the three conditions.
- [Galindo, A Complexity Dichotomy for Quantum Invariants of 3-Manifolds](https://arxiv.org/abs/2605.06984), context on the manifold restriction.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
