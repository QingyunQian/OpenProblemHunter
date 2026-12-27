# PC-11440 · All-POVM locality of the red-triangle estimate by a rational PPT decomposition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011440/) · **full solution**

Yes. The exact normalized tomography matrix splits into a locally rotated Werner state at visibility 0.6919 and a separable remainder. Both the unnormalized remainder and its partial transpose dominate 0.0001 times the identity. This gives one common local model for all finite-outcome POVMs, even throughout a trace-one Frobenius ball of radius 0.0001.

The state-specific step is an exact rational certificate, including the asymmetric marginals and a robustness margin. The general order-three upper bound and the all-POVM Werner theorem are due to Marseille Team Maths and Zhang et al., respectively. Their proofs are used as external results. The claim concerns the stated single-copy bipartite experiment.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

Run `python3 verify.py` with SymPy (tested with 1.14.0). It checks strict inequalities with rational arithmetic.

## Sources

- [Villegas-Aguilar et al., photonic experiment](https://arxiv.org/abs/2309.06501), Fig. 3. The decimals used here are those in the question.
- [Marseille Team Maths, The real Grothendieck constant of order four exceeds 3/2](https://hexagonmath.org/pdf/2612.01243v1#page=2), Theorem 1.1, order-three part ([Zenodo DOI](https://doi.org/10.5281/zenodo.25087810)).
- [Zhang, Zang, Bai and Chen, Exact Locality Bound for Two-Qubit Werner States](https://arxiv.org/abs/2612.41286v1), Eq. (2) and the ensuing two-party POVM theorem.
- [Horodecki, Horodecki and Horodecki, Separability of Mixed States](https://arxiv.org/abs/quant-ph/9605038), the two-qubit PPT criterion.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
