# PC-1375 · Polynomial-rank rainbow scar spans need intervals of length L minus O(log L)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1375) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the model in #3197 a scar span of rank r containing the rainbow vector needs interval length at least L-log2(r)+log2(7/4) for proper invariant spans reconstructed at length below L. The exponentially large unconstrained subspace can be counted exactly for a single vector.

The endpoint argument of #3197 excludes lengths through half the chain. Here the exact free-space count for a single vector and the two crossing-bond projections give a stronger rank-dependent bound, conditional on inclusion of the specified scar.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3197](https://github.com/OpenRSI-Foundation/physics-commons/issues/3197). Related background is available in [arXiv 2107.03416](https://arxiv.org/abs/2107.03416).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
