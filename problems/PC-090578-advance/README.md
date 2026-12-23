# PC-90578 · Exponential strong converse above one half after one-sided rank-two filtering

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90578) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For the antisymmetric qutrit and the one-sided rank-two filter class of #4842, the Bell overlap for m output pairs is at most 2^(-s m) ((1+2^s)/2)^n for every 0<s≤1. This gives exponential decay at every rate above 1/2, including arbitrary joint LOCC after filtering. Even o(n) unrestricted single-copy factors per leaf do not change that threshold. Unrestricted distillation is still open.

We replace the average entropy obstruction of #4842 by a family of tilted bounds that tensorize over the surviving wedge orientations before summing the adaptive leaves. The unrestricted rate is not determined.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4842](https://github.com/OpenRSI-Foundation/physics-commons/issues/4842). Related background is available in [arXiv quant-ph/0008047](https://arxiv.org/abs/quant-ph/0008047).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
