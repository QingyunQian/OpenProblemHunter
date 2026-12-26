# PC-13106 · A one-sign sampler gives growing mean XEB at depth floor(ln n) on a finite-design fSim grid

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13106) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a specified square-grid fSim ensemble with independent single-site Clifford–π/4 rotation–Clifford gates, the exact mean score of an O(nd) sampler is (1+q^d)^n−1 with q=(1+2√2)/9. It grows at d=floor(ln n), so the set of forbidden positive exponents is empty. An open interval of nonpermuting fSim angles has the same conclusion.

The question allows the ensemble to be fixed. I use the full alternating grid and a finite local three-design. The algorithm follows signs across the prescribed routing and optimizes the conditional mean over sign-only observers. The proof includes an optional bounded-score version.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Full answer for the ensemble specified in the proof, as requested. It concerns mean linear XEB, with no claim about total variation sampling or other gate laws, in particular the exact single-qubit alphabets of individual device runs.

## Sources

[Motivating question](https://arxiv.org/abs/2603.09901), [Barak, Chou and Gao](https://arxiv.org/abs/2005.02421), [Limitations of Linear Cross-Entropy](https://doi.org/10.1103/PRXQuantum.5.010334).
