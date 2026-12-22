# PC-90429 · Single-copy Gibbs testing from endpoint purity and reverse entropy alone

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90429) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

The single-copy O(n^(k/2)/epsilon^2) upper bound of #3971 extends to any temperature under two dimension-free endpoint promises. No bounds on inverse moments, intermediate purity or the spectral width of the exponent are required. This does not give a uniform low-temperature theorem over the original class.

The earlier curvature argument used bounded inverse moments along the full exponent segment. We remove that hypothesis by deleting a small low-density eigenspace and using low-degree fourth moments.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#3971](https://github.com/OpenRSI-Foundation/physics-commons/issues/3971). Related background is available in [arXiv 0810.2435](https://arxiv.org/abs/0810.2435) · [arXiv 2603.29809](https://arxiv.org/abs/2603.29809).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
