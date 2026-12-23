# PC-90576 · A two-logarithm conditional tomography threshold for the rounded sampling premise

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90576) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

Under the stated sampler premise, for any k=O(log n) selected sites and any fixed remaining output b, a randomized polynomial-time NP-oracle algorithm estimates the unnormalized conditional rank-one matrix with expected trace error O(2^(k−n) 2^(k/2)/n). Thus relative-to-mean error vanishes up to (2−ε) log₂ n sites. This improves the 5^(k/2) factor of #4856. No hierarchy collapse is inferred.

The conditional rounding and hiding of #4856 are retained. A Hilbert-space measurement inequality and absolute-residual fitting replace its linear dual inversion.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#4856](https://github.com/OpenRSI-Foundation/physics-commons/issues/4856). Related background is available in [arXiv 1803.04402](https://arxiv.org/abs/1803.04402).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
