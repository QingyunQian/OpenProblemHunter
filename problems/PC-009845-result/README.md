# PC-9845 · Two NP barriers for near-top Pauli amplification and an effective commuting decomposition

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9845) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

A separating stabilizer witness exists if the gap exceeds (1+√2) times the allowed YES shortfall from the Pauli budget. More generally it suffices to keep logarithmically many exceptional strings after deleting less than half the gap in weight, with all remaining ordinary strings commuting. Amplifiability itself gives a polynomial-time commuting-plus-residual decomposition of residual weight O(1/t) on YES instances. We do not decide QMA-hardness in the remaining regime.

We derive a stabilizer deficit bound and a weighted graph algorithm controlling the exceptional part in the amplified energy units. This uses the upper-bound convention in the problem.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See  [arXiv 2403.13084](https://arxiv.org/abs/2403.13084) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
