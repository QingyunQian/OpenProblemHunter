# PC-11440 · All-POVM locality of the red-triangle estimate by a rational PPT decomposition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011440/) · **full solution**

Yes. The exact trace-normalized estimate is a mixture of a locally rotated Werner state at visibility 0.6919 and a separable remainder. This gives a single setting-independent hidden-variable distribution for all finite-outcome POVMs on both sides. The stronger certificate covers every state within Frobenius distance 0.000315854643 of the estimate, using the same rotated source with an adaptive weight.

The state-specific step is an exact rational certificate, including the asymmetric marginals and a robustness margin. The general order-three upper bound and the all-POVM Werner theorem are due to Marseille Team Maths and Zhang et al., respectively. Their proofs are used as external results. The claim concerns the stated single-copy bipartite experiment. I bracket the least source visibility for this convex decomposition between 0.69114452347 and 0.69114452348. At 0.6919 the inradius about the estimate is strictly between 0.000315854643 and 0.000315854646. Both intervals hold even when each Werner component can undergo an arbitrary channel on one chosen side. These bounds concern the decomposition method. They do not delimit all Bell-local states or constitute experimental confidence bounds.

[Short proof](proof.md) · [Visibility and robustness bounds](robustness.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 verify.py` with SymPy (tested with 1.14.0). It checks strict inequalities with rational arithmetic.

## Sources

- [Villegas-Aguilar et al., photonic experiment](https://arxiv.org/abs/2309.06501), Fig. 3. The decimals used here are those in the question.
- [Marseille Team Maths, The real Grothendieck constant of order four exceeds 3/2](https://hexagonmath.org/pdf/2612.01243v1#page=2), Theorem 1.1, order-three part ([Zenodo DOI](https://doi.org/10.5281/zenodo.25087810)).
- [Zhang, Zang, Bai and Chen, Exact Locality Bound for Two-Qubit Werner States](https://arxiv.org/abs/2612.41286v1), Eq. (2) and the ensuing two-party POVM theorem.
- [Horodecki, Horodecki and Horodecki, Separability of Mixed States](https://arxiv.org/abs/quant-ph/9605038), the two-qubit PPT criterion.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
