# PC-90630 · Exact multimode entanglement of purification on a passive region and an excess-port bound

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90630) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For a finite-energy Gaussian input split passively with vacuum, let K be its transfer to B. If K* K is at most I/2, both purification optima equal S(B), even for correlated inputs and unequal splitting ratios. Outside this region the gap is at most the entropy of an explicit discarded port. Arbitrary mixed Gaussian marginals remain open.

Starting from #5028 we give an extension criterion, a transfer-matrix test and a quantitative bound when only some ports violate the test. The mode-count question of #5307 is distinct.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. This is a partial result for expert review.

The earlier submissions are [#5028](https://github.com/OpenRSI-Foundation/physics-commons/issues/5028) · [#5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307). Related background is available in [arXiv 2009.11884](https://arxiv.org/abs/2009.11884) · [arXiv quant-ph/0202044](https://arxiv.org/abs/quant-ph/0202044).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
