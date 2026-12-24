# [PC-14469 · The five-eigenvalue test holds, with a sharp threshold in every square dimension](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14469)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Yes. Every complex subspace of d by d matrices of dimension greater than d(d−1)/2 contains a nonzero normal matrix. Applying this to the block-positive witness argument of An and Lee gives the sharp largest permissible count of smallest eigenvalues, d(d+1)/2−1, hence five for qutrits.

The proof uses mod-two transversality on a smooth compact parameter space. The exact rank checks supplement that argument. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

An and Lee, especially Lemma 5 and the normal-matrix witness argument https://arxiv.org/abs/2609.34255

Text and data CC BY 4.0. Code Apache-2.0.
