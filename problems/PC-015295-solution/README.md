# PC-15295 · A polynomial recognition test for TQFT contractions by third multiplicative differences

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015295/) · **full solution**

For both Bridges–Samperton families the three conditions hold exactly for abelian pointed fusion with every local scalar table in its given gauge quadratic on the independent object labels. Test constancy of all second multiplicative differences. The largest table has three independent labels. After the fusion test the strengthened recognition bound is O(|A|^3) bounded-size algebraic comparisons with polynomial bit complexity.

The subgroup-chain test in uniform.md uses fewer than four comparisons per table entry on average. The same supplement gives polynomial-time evaluation for variable positive instances, returning an exact normalized phase histogram with a factored common scalar.

The necessity proof uses a swap of two rows in a product with shared last variable. It cancels the weight of the fusion graph without any additional pinning constraints. Sufficiency treats arbitrary partial sums, including cancellations, and verifies all three conditions. This addresses arbitrary tensor networks, complementing the closed-manifold classification. The revision includes joint purification for arbitrary finite tuples and a faster test with explicit witnesses. The two Python files test the original and improved scalar algorithms and the phase counts after diagram extraction. They use exact arithmetic, including over even-order groups.

[Proof](proof.md) · [Linear comparison bound and variable inputs](uniform.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 -B quadratic.py` for the [finite checks](check.txt) of the scalar comparison algorithm, then run `python3 -B uniform.py` for the subgroup-chain and contraction checks. [Initial version](https://github.com/QingyunQian/OpenProblemHunter/tree/c4918264a5c07ef33c859eb9fe0f4122d4842596/problems/PC-015295-solution).

## Sources

- [Bridges and Samperton, Towards a Complexity-Theoretic Dichotomy for TQFT Invariants](https://arxiv.org/pdf/2503.02945), Section 2, full version with the modular tensors. [TQC version](https://doi.org/10.4230/LIPIcs.TQC.2025.5).
- [Cai and Chen, Complexity of Counting CSP with Complex Weights](https://arxiv.org/abs/1111.2384), fixed-language dichotomy.
- [Liu and Meng, From Block Orthogonality to Decidability in Complex-Weighted Counting CSP](https://arxiv.org/abs/2608.14845v2), Section 2 and Appendix F.2, generated functions, legal joint purification and the three conditions.
- [Galindo, A Complexity Dichotomy for Quantum Invariants of 3-Manifolds](https://arxiv.org/abs/2605.06984), context on the manifold restriction.
- [Cai, Chen, Lipton and Lu, On Tractable Exponential Sums](https://arxiv.org/abs/1005.2632), related algorithms for quadratic polynomial sums.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
