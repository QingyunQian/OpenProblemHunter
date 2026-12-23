# PC-8217 · Bounded degree at any fixed energy-density tolerance by a randomized reduction

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8217) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For fixed dimension, locality and any fixed δ>0, a classical randomized polynomial-time map gives degree O_(δ,k,d)(1), unchanged locality and dimension, and normalized minimum energy within δ with probability at least 2/3. The output has O_(δ,k,d)(m) terms. This gives the frustrated constant-gap version under randomized reductions. It does not preserve exact frustration freeness or give a deterministic reduction.

No earlier solution issue located. This uses the informationally complete measurement method of Brandão and Harrow. The new construction cuts between separated degree scales, retains arbitrary entanglement inside each band and samples embeddings of whole bands.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

See  [arXiv 0811.3412](https://arxiv.org/abs/0811.3412) · [arXiv 1310.0017](https://arxiv.org/abs/1310.0017) · [arXiv 1804.11084](https://arxiv.org/abs/1804.11084) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
