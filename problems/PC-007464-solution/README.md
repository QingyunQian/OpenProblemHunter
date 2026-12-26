# [PC-7464 · Does the generic three-loop wheel have rigidity at most two?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007464/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The full generic three-loop wheel reduces to a two-variable K3 integral

**Claim** · full solution

The rigidity of the uncut wheel is at most two. I integrate four of the six positive parameters polylogarithmically, including the dependence of the moving letters at the last step. The only two square roots needed branch along smooth transverse (2,2) curves. Their simultaneous cover is a K3, and the result is its holomorphic measure with weight-at-most-four multiple polylogarithm insertions.

The result is for generic kinematics by continuation from the Euclidean branch. It proves the requested upper bound, with a relative integration region and MPL insertions. It does not claim a reduction to a constant linear combination of closed periods or an optimal lower bound.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Embedding Feynman Integral (Calabi-Yau) Geometries in Weighted Projective Space, Eqs. (3.7)–(3.14), Appendix C](https://arxiv.org/pdf/1910.01534) supplies the six-fold wheel integral and the original threefold residue.
- [The Stratification of Rigidity, Eq. (4.2) and discussion](https://arxiv.org/pdf/2207.00596) and [Prescriptive Unitarity and Rigidity at Two Loops, Appendix C](https://arxiv.org/pdf/2305.00394) give the conjecture and collinear motivation.
- [Panzer, Algorithms for the symbolic integration of hyperlogarithms](https://arxiv.org/pdf/1403.3385) treats the variable-letter and regularized hyperlogarithm methods.
- [My separate calculation of the transverse cut](https://github.com/QingyunQian/OpenProblemHunter/tree/cbbb33f5b774840aad7a381b9065b2ef1b17014c/problems/PC-012438-solution) concerns homology and periods of the collinear residue. No identification of that model with the surface here is used.

Text and data CC BY 4.0. Code Apache-2.0.
